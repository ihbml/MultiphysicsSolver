//! GPU 3D post-processing pass (`post_viz.wgsl`):
//! - Multi-layer translucent Marching-Tetrahedra isosurfaces
//! - Scale-invariant front-to-back 3D volumetric raymarching (`Rgba8Unorm`)
//! - Crossed-ribbon RK4 streamlines with travelling comet pulses
//! - Extra multi-plane slices P2 (Cyan) & P3 (Violet) + optional bounds wireframe

use std::sync::Arc;

use bytemuck::{Pod, Zeroable};
use eframe::wgpu;
use eframe::wgpu::util::DeviceExt;
use glam::{DVec3, Vec3};

use crate::io::SurfaceRenderData;
use crate::render::colormaps::{build_lut_rgba_ex, ColormapId};
use crate::render::marching_tetrahedra::{extract_isosurface, IsoVertexGpu};
use crate::render::streamlines::{build_streamline_ribbons, StreamlineVertexGpu};
use crate::render::volume_grid::{VolumeGrid3D, DEFAULT_GRID_DIMS};
use crate::state::post_state::{PostState, ScalarFieldId};
use crate::state::post_viz_state::VolumeTransferPreset;

#[repr(C)]
#[derive(Debug, Clone, Copy, Pod, Zeroable)]
pub struct PostVizUniforms {
    pub vol_min: [f32; 4],
    pub vol_max: [f32; 4],
    pub vol_params: [f32; 4],
    pub iso_ranges_0: [f32; 4],
    pub iso_ranges_1: [f32; 4],
    pub iso_ranges_2: [f32; 4],
    pub iso_tint_0: [f32; 4],
    pub iso_tint_1: [f32; 4],
    pub iso_tint_2: [f32; 4],
    pub stream_params: [f32; 4],
    pub flags: [u32; 4],
    pub plane_origin: [f32; 4], // w = active_field min_val for extra slices
    pub plane_normal: [f32; 4], // w = active_field max_val for extra slices
}

#[repr(C)]
#[derive(Debug, Clone, Copy, Pod, Zeroable)]
struct ExtraSliceVertGpu {
    pos: [f32; 3],
    scalar: f32,
    uv: [f32; 2],
    opacity: f32,
    flags_f: f32,
}

#[repr(C)]
#[derive(Debug, Clone, Copy, Pod, Zeroable)]
struct BoxVertGpu {
    unit_pos: [f32; 3],
}

fn srgb_f32_to_linear(s: f32) -> f32 {
    let c = s.clamp(0.0, 1.0);
    if c <= 0.04045 { c / 12.92 } else { ((c + 0.055) / 1.055).powf(2.4) }
}

fn preset_id(preset: VolumeTransferPreset) -> f32 {
    match preset {
        VolumeTransferPreset::ThermalPlume => 0.0,
        VolumeTransferPreset::WakeCloud => 1.0,
        VolumeTransferPreset::VortexCore => 2.0,
        VolumeTransferPreset::FullField => 3.0,
    }
}

fn compute_grid_hash(surf: &SurfaceRenderData, post: &PostState) -> u64 {
    let mut h = 0xcbf2_9ce4_8422_2325_u64;
    let mix = |acc: &mut u64, v: u64| {
        *acc ^= v;
        *acc = acc.wrapping_mul(0x0100_0000_01b3_u64);
    };
    mix(&mut h, surf.positions_f64.len() as u64);
    mix(&mut h, surf.tri_group_id.len() as u64);
    for &c in surf.aabb_min.iter().chain(surf.aabb_max.iter()) {
        mix(&mut h, c.to_bits());
    }
    mix(&mut h, post.insitu_slice_points.len() as u64);
    mix(&mut h, post.insitu_slice_scalars.len() as u64);
    mix(&mut h, post.cell_vectors.len() as u64);
    h
}

/// CCW outward unit cube `[0, 1]^3` triangles for back-face volumetric raymarching.
fn build_unit_box_verts() -> [BoxVertGpu; 36] {
    [
        [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [1.0, 1.0, 1.0],
        [1.0, 0.0, 0.0], [1.0, 1.0, 1.0], [1.0, 0.0, 1.0],
        [0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 1.0, 1.0],
        [0.0, 0.0, 0.0], [0.0, 1.0, 1.0], [0.0, 1.0, 0.0],
        [0.0, 1.0, 0.0], [0.0, 1.0, 1.0], [1.0, 1.0, 1.0],
        [0.0, 1.0, 0.0], [1.0, 1.0, 1.0], [1.0, 1.0, 0.0],
        [0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 0.0, 1.0],
        [0.0, 0.0, 0.0], [1.0, 0.0, 1.0], [0.0, 0.0, 1.0],
        [0.0, 0.0, 1.0], [1.0, 0.0, 1.0], [1.0, 1.0, 1.0],
        [0.0, 0.0, 1.0], [1.0, 1.0, 1.0], [0.0, 1.0, 1.0],
        [0.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 1.0, 0.0],
        [0.0, 0.0, 0.0], [1.0, 1.0, 0.0], [1.0, 0.0, 0.0],
    ].map(|unit_pos| BoxVertGpu { unit_pos })
}

fn build_unit_box_wire_verts() -> [BoxVertGpu; 24] {
    [
        [0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0],
        [1.0, 1.0, 0.0], [0.0, 1.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 0.0],
        [0.0, 0.0, 1.0], [1.0, 0.0, 1.0], [1.0, 0.0, 1.0], [1.0, 1.0, 1.0],
        [1.0, 1.0, 1.0], [0.0, 1.0, 1.0], [0.0, 1.0, 1.0], [0.0, 0.0, 1.0],
        [0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [1.0, 0.0, 1.0],
        [1.0, 1.0, 0.0], [1.0, 1.0, 1.0], [0.0, 1.0, 0.0], [0.0, 1.0, 1.0],
    ].map(|unit_pos| BoxVertGpu { unit_pos })
}

#[allow(clippy::too_many_arguments)]
fn make_pipeline(
    device: &wgpu::Device,
    layout: &wgpu::PipelineLayout,
    shader: &wgpu::ShaderModule,
    label: &str,
    vs: &str,
    fs: &str,
    stride: usize,
    attrs: &[wgpu::VertexAttribute],
    topology: wgpu::PrimitiveTopology,
    cull_mode: Option<wgpu::Face>,
    depth_format: wgpu::TextureFormat,
    depth_write: bool,
    color_format: wgpu::TextureFormat,
    blend: wgpu::BlendState,
    msaa_samples: u32,
) -> wgpu::RenderPipeline {
    device.create_render_pipeline(&wgpu::RenderPipelineDescriptor {
        label: Some(label),
        layout: Some(layout),
        vertex: wgpu::VertexState {
            module: shader,
            entry_point: Some(vs),
            compilation_options: Default::default(),
            buffers: &[wgpu::VertexBufferLayout {
                array_stride: stride as wgpu::BufferAddress,
                step_mode: wgpu::VertexStepMode::Vertex,
                attributes: attrs,
            }],
        },
        primitive: wgpu::PrimitiveState {
            topology,
            front_face: wgpu::FrontFace::Ccw,
            cull_mode,
            ..Default::default()
        },
        depth_stencil: Some(wgpu::DepthStencilState {
            format: depth_format,
            depth_write_enabled: depth_write,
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
            module: shader,
            entry_point: Some(fs),
            compilation_options: Default::default(),
            targets: &[Some(wgpu::ColorTargetState {
                format: color_format,
                blend: Some(blend),
                write_mask: wgpu::ColorWrites::ALL,
            })],
        }),
        multiview: None,
        cache: None,
    })
}

pub struct PostVizPass {
    iso_pipeline: wgpu::RenderPipeline,
    vol_pipeline: wgpu::RenderPipeline,
    stream_pipeline: wgpu::RenderPipeline,
    extra_slice_pipeline: wgpu::RenderPipeline,
    bounds_wire_pipeline: wgpu::RenderPipeline,
    post_bgl: wgpu::BindGroupLayout,
    uniform_buf: wgpu::Buffer,
    lut_tex: wgpu::Texture,
    lut_view: wgpu::TextureView,
    lut_sampler: wgpu::Sampler,
    vol_tex: wgpu::Texture,
    vol_view: wgpu::TextureView,
    vol_sampler: wgpu::Sampler,
    vol_dims: [usize; 3],
    bind_group: wgpu::BindGroup,
    iso_vb: Option<wgpu::Buffer>,
    iso_vert_count: u32,
    stream_vb: Option<wgpu::Buffer>,
    stream_vert_count: u32,
    extra_slice_vb: Option<wgpu::Buffer>,
    extra_slice_vert_count: u32,
    vol_box_vb: wgpu::Buffer,
    vol_wire_vb: wgpu::Buffer,
    grid: Option<Arc<VolumeGrid3D>>,
    grid_field: Option<ScalarFieldId>,
    grid_hash_tag: u64,
    extra_grids: Vec<(ScalarFieldId, Arc<VolumeGrid3D>)>,
    vol_box_min: [f32; 3],
    vol_box_max: [f32; 3],
    vol_enabled: bool,
    vol_bounds_wire: bool,
    vol_uploaded_field: Option<ScalarFieldId>,
    iso_enabled: bool,
    stream_enabled: bool,
    extra_slice_enabled: bool,
    iso_layer_ranges: [[f32; 2]; 3],
    stream_speed_range: [f32; 2],
}

impl PostVizPass {
    pub fn new(
        device: &wgpu::Device,
        frame_bgl: &wgpu::BindGroupLayout,
        color_format: wgpu::TextureFormat,
        depth_format: wgpu::TextureFormat,
        msaa_samples: u32,
    ) -> Self {
        let shader = device.create_shader_module(wgpu::ShaderModuleDescriptor {
            label: Some("cfd_post_viz_shaders"),
            source: wgpu::ShaderSource::Wgsl(include_str!("post_viz.wgsl").into()),
        });

        let tex_entry = |binding: u32, view_dimension: wgpu::TextureViewDimension| {
            wgpu::BindGroupLayoutEntry {
                binding,
                visibility: wgpu::ShaderStages::FRAGMENT,
                ty: wgpu::BindingType::Texture {
                    sample_type: wgpu::TextureSampleType::Float { filterable: true },
                    view_dimension,
                    multisampled: false,
                },
                count: None,
            }
        };
        let smp_entry = |binding: u32| wgpu::BindGroupLayoutEntry {
            binding,
            visibility: wgpu::ShaderStages::FRAGMENT,
            ty: wgpu::BindingType::Sampler(wgpu::SamplerBindingType::Filtering),
            count: None,
        };
        let post_bgl = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
            label: Some("cfd_post_viz_bgl"),
            entries: &[
                wgpu::BindGroupLayoutEntry {
                    binding: 0,
                    visibility: wgpu::ShaderStages::VERTEX_FRAGMENT,
                    ty: wgpu::BindingType::Buffer {
                        ty: wgpu::BufferBindingType::Uniform,
                        has_dynamic_offset: false,
                        min_binding_size: None,
                    },
                    count: None,
                },
                tex_entry(1, wgpu::TextureViewDimension::D2),
                smp_entry(2),
                tex_entry(3, wgpu::TextureViewDimension::D3),
                smp_entry(4),
            ],
        });
        let layout = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
            label: Some("cfd_post_viz_layout"),
            bind_group_layouts: &[frame_bgl, &post_bgl],
            push_constant_ranges: &[],
        });

        let tri = wgpu::PrimitiveTopology::TriangleList;
        let alpha = wgpu::BlendState::ALPHA_BLENDING;
        let premul = wgpu::BlendState::PREMULTIPLIED_ALPHA_BLENDING;

        let iso_attrs = wgpu::vertex_attr_array![0 => Float32x3, 1 => Float32x3, 2 => Float32, 3 => Uint32];
        let iso_pipeline = make_pipeline(
            device, &layout, &shader, "cfd_pv_iso_pipe", "vs_iso", "fs_iso",
            std::mem::size_of::<IsoVertexGpu>(), &iso_attrs, tri, None,
            depth_format, false, color_format, alpha, msaa_samples,
        );
        let box_attrs = wgpu::vertex_attr_array![0 => Float32x3];
        let vol_pipeline = make_pipeline(
            device, &layout, &shader, "cfd_pv_vol_pipe", "vs_vol", "fs_vol",
            std::mem::size_of::<BoxVertGpu>(), &box_attrs, tri, Some(wgpu::Face::Front),
            depth_format, false, color_format, premul, msaa_samples,
        );
        let stream_attrs = wgpu::vertex_attr_array![
            0 => Float32x3, 1 => Float32x3, 2 => Float32, 3 => Float32, 4 => Float32, 5 => Float32
        ];
        let stream_pipeline = make_pipeline(
            device, &layout, &shader, "cfd_pv_stream_pipe", "vs_stream", "fs_stream",
            std::mem::size_of::<StreamlineVertexGpu>(), &stream_attrs, tri, None,
            depth_format, true, color_format, alpha, msaa_samples,
        );
        let es_attrs = wgpu::vertex_attr_array![
            0 => Float32x3, 1 => Float32, 2 => Float32x2, 3 => Float32, 4 => Float32
        ];
        let extra_slice_pipeline = make_pipeline(
            device, &layout, &shader, "cfd_pv_extra_slice_pipe", "vs_extra_slice", "fs_extra_slice",
            std::mem::size_of::<ExtraSliceVertGpu>(), &es_attrs, tri, None,
            depth_format, false, color_format, alpha, msaa_samples,
        );
        let bounds_wire_pipeline = make_pipeline(
            device, &layout, &shader, "cfd_pv_bounds_wire_pipe", "vs_wire", "fs_wire",
            std::mem::size_of::<BoxVertGpu>(), &box_attrs, wgpu::PrimitiveTopology::LineList, None,
            depth_format, false, color_format, alpha, msaa_samples,
        );

        let uniform_buf = device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: Some("cfd_post_viz_uniforms"),
            contents: bytemuck::bytes_of(&PostVizUniforms::zeroed()),
            usage: wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST,
        });
        let lut_tex = device.create_texture(&wgpu::TextureDescriptor {
            label: Some("post_viz_lut_tex"),
            size: wgpu::Extent3d { width: 256, height: 1, depth_or_array_layers: 1 },
            mip_level_count: 1,
            sample_count: 1,
            dimension: wgpu::TextureDimension::D2,
            format: wgpu::TextureFormat::Rgba8UnormSrgb,
            usage: wgpu::TextureUsages::TEXTURE_BINDING | wgpu::TextureUsages::COPY_DST,
            view_formats: &[],
        });
        let lut_view = lut_tex.create_view(&wgpu::TextureViewDescriptor::default());
        let lut_sampler = device.create_sampler(&wgpu::SamplerDescriptor {
            label: Some("post_viz_lut_smp"),
            address_mode_u: wgpu::AddressMode::ClampToEdge,
            address_mode_v: wgpu::AddressMode::ClampToEdge,
            mag_filter: wgpu::FilterMode::Nearest,
            min_filter: wgpu::FilterMode::Nearest,
            ..Default::default()
        });

        let vol_dims = DEFAULT_GRID_DIMS;
        let (vol_tex, vol_view) = Self::create_vol_texture(device, vol_dims);
        let vol_sampler = device.create_sampler(&wgpu::SamplerDescriptor {
            label: Some("post_viz_vol_smp"),
            address_mode_u: wgpu::AddressMode::ClampToEdge,
            address_mode_v: wgpu::AddressMode::ClampToEdge,
            address_mode_w: wgpu::AddressMode::ClampToEdge,
            mag_filter: wgpu::FilterMode::Linear,
            min_filter: wgpu::FilterMode::Linear,
            mipmap_filter: wgpu::FilterMode::Nearest,
            ..Default::default()
        });
        let bind_group = Self::make_bind_group(
            device, &post_bgl, &uniform_buf, &lut_view, &lut_sampler, &vol_view, &vol_sampler,
        );
        let vol_box_vb = device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: Some("cfd_pv_vol_box_vb"),
            contents: bytemuck::cast_slice(&build_unit_box_verts()),
            usage: wgpu::BufferUsages::VERTEX,
        });
        let vol_wire_vb = device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: Some("cfd_pv_vol_wire_vb"),
            contents: bytemuck::cast_slice(&build_unit_box_wire_verts()),
            usage: wgpu::BufferUsages::VERTEX,
        });

        Self {
            iso_pipeline, vol_pipeline, stream_pipeline, extra_slice_pipeline, bounds_wire_pipeline,
            post_bgl, uniform_buf, lut_tex, lut_view, lut_sampler, vol_tex, vol_view, vol_sampler,
            vol_dims, bind_group, iso_vb: None, iso_vert_count: 0, stream_vb: None,
            stream_vert_count: 0, extra_slice_vb: None, extra_slice_vert_count: 0,
            vol_box_vb, vol_wire_vb, grid: None, grid_field: None, grid_hash_tag: 0,
            extra_grids: Vec::new(), vol_box_min: [-0.05; 3], vol_box_max: [0.05; 3],
            vol_enabled: false, vol_bounds_wire: false, vol_uploaded_field: None,
            iso_enabled: false, stream_enabled: false, extra_slice_enabled: false,
            iso_layer_ranges: [[0.0, 1.0]; 3], stream_speed_range: [0.0, 1.0],
        }
    }

    fn create_vol_texture(device: &wgpu::Device, dims: [usize; 3]) -> (wgpu::Texture, wgpu::TextureView) {
        let tex = device.create_texture(&wgpu::TextureDescriptor {
            label: Some("post_viz_vol_tex"),
            size: wgpu::Extent3d {
                width: dims[0].max(1) as u32,
                height: dims[1].max(1) as u32,
                depth_or_array_layers: dims[2].max(1) as u32,
            },
            mip_level_count: 1,
            sample_count: 1,
            dimension: wgpu::TextureDimension::D3,
            format: wgpu::TextureFormat::Rgba8Unorm,
            usage: wgpu::TextureUsages::TEXTURE_BINDING | wgpu::TextureUsages::COPY_DST,
            view_formats: &[],
        });
        let view = tex.create_view(&wgpu::TextureViewDescriptor::default());
        (tex, view)
    }

    fn make_bind_group(
        device: &wgpu::Device,
        layout: &wgpu::BindGroupLayout,
        uniform_buf: &wgpu::Buffer,
        lut_view: &wgpu::TextureView,
        lut_sampler: &wgpu::Sampler,
        vol_view: &wgpu::TextureView,
        vol_sampler: &wgpu::Sampler,
    ) -> wgpu::BindGroup {
        device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: Some("cfd_post_viz_bg"),
            layout,
            entries: &[
                wgpu::BindGroupEntry { binding: 0, resource: uniform_buf.as_entire_binding() },
                wgpu::BindGroupEntry { binding: 1, resource: wgpu::BindingResource::TextureView(lut_view) },
                wgpu::BindGroupEntry { binding: 2, resource: wgpu::BindingResource::Sampler(lut_sampler) },
                wgpu::BindGroupEntry { binding: 3, resource: wgpu::BindingResource::TextureView(vol_view) },
                wgpu::BindGroupEntry { binding: 4, resource: wgpu::BindingResource::Sampler(vol_sampler) },
            ],
        })
    }

    pub fn upload_lut(&self, queue: &wgpu::Queue, cmap: ColormapId, bands: u32, reversed: bool) {
        let bytes = build_lut_rgba_ex(cmap, bands, reversed);
        queue.write_texture(
            wgpu::TexelCopyTextureInfo {
                texture: &self.lut_tex,
                mip_level: 0,
                origin: wgpu::Origin3d::ZERO,
                aspect: wgpu::TextureAspect::All,
            },
            &bytes,
            wgpu::TexelCopyBufferLayout { offset: 0, bytes_per_row: Some(256 * 4), rows_per_image: Some(1) },
            wgpu::Extent3d { width: 256, height: 1, depth_or_array_layers: 1 },
        );
    }

    fn get_or_build_field_grid(
        primary: &Arc<VolumeGrid3D>,
        primary_field: ScalarFieldId,
        cache: &mut Vec<(ScalarFieldId, Arc<VolumeGrid3D>)>,
        surf: &SurfaceRenderData,
        post: &PostState,
        render_origin: DVec3,
        field: ScalarFieldId,
    ) -> Arc<VolumeGrid3D> {
        if field == primary_field {
            return Arc::clone(primary);
        }
        if let Some(pos) = cache.iter().position(|(f, _)| *f == field) {
            return Arc::clone(&cache[pos].1);
        }
        let g = Arc::new(VolumeGrid3D::build(surf, post, render_origin, field));
        cache.push((field, Arc::clone(&g)));
        g
    }

    fn upload_volume_grid(&mut self, device: &wgpu::Device, queue: &wgpu::Queue, grid: &VolumeGrid3D) {
        if self.vol_dims != grid.dims {
            let (tex, view) = Self::create_vol_texture(device, grid.dims);
            self.vol_tex = tex;
            self.vol_view = view;
            self.vol_dims = grid.dims;
            self.bind_group = Self::make_bind_group(
                device, &self.post_bgl, &self.uniform_buf,
                &self.lut_view, &self.lut_sampler, &self.vol_view, &self.vol_sampler,
            );
        }
        let packed = grid.pack_rgba8_volume();
        queue.write_texture(
            wgpu::TexelCopyTextureInfo {
                texture: &self.vol_tex,
                mip_level: 0,
                origin: wgpu::Origin3d::ZERO,
                aspect: wgpu::TextureAspect::All,
            },
            &packed,
            wgpu::TexelCopyBufferLayout {
                offset: 0,
                bytes_per_row: Some(grid.dims[0] as u32 * 4),
                rows_per_image: Some(grid.dims[1] as u32),
            },
            wgpu::Extent3d {
                width: grid.dims[0] as u32,
                height: grid.dims[1] as u32,
                depth_or_array_layers: grid.dims[2] as u32,
            },
        );
        self.vol_box_min = grid.min_rel;
        self.vol_box_max = grid.max_rel;
    }

    pub fn rebuild_if_needed(
        &mut self,
        device: &wgpu::Device,
        queue: &wgpu::Queue,
        surf: &SurfaceRenderData,
        post: &PostState,
        render_origin: DVec3,
        selected_patch: Option<u32>,
    ) {
        self.vol_enabled = post.viz.volume.enabled;
        self.vol_bounds_wire = post.viz.volume.show_bounds_wire;
        self.iso_enabled = post.viz.iso.layers.iter().any(|l| l.enabled);
        self.stream_enabled = post.viz.streamlines.enabled;
        self.extra_slice_enabled = post.viz.planes[1].enabled || post.viz.planes[2].enabled;

        let hash_tag = compute_grid_hash(surf, post);
        let need_grid = post.viz.dirty_volume
            || self.grid.is_none()
            || self.grid_field != Some(post.active_field)
            || self.grid_hash_tag != hash_tag;
        if need_grid {
            let built = VolumeGrid3D::build(surf, post, render_origin, post.active_field);
            let (mut lo, mut hi) = (f32::INFINITY, f32::NEG_INFINITY);
            for &v in &built.velocities {
                let s = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
                if s.is_finite() { lo = lo.min(s); hi = hi.max(s); }
            }
            self.stream_speed_range = if lo.is_finite() && hi.is_finite() {
                [lo, hi.max(lo + 1.0e-3)]
            } else { [0.0, 1.0] };
            self.vol_box_min = built.min_rel;
            self.vol_box_max = built.max_rel;
            self.grid = Some(Arc::new(built));
            self.grid_field = Some(post.active_field);
            self.grid_hash_tag = hash_tag;
            self.extra_grids.clear();
            self.vol_uploaded_field = None;
        }

        let need_vol_tex = self.vol_enabled
            && (need_grid || self.vol_uploaded_field != Some(post.viz.volume.field));
        let need_iso = need_grid || post.viz.dirty_iso;
        let need_stream = need_grid || post.viz.dirty_streamlines;
        let need_planes = need_grid || post.viz.dirty_planes;
        if !need_vol_tex && !need_iso && !need_stream && !need_planes { return; }

        let primary_grid = self.grid.as_ref().map(Arc::clone).expect("grid built above");
        let primary_field = post.active_field;

        if need_vol_tex {
            let vg = Self::get_or_build_field_grid(
                &primary_grid, primary_field, &mut self.extra_grids,
                surf, post, render_origin, post.viz.volume.field,
            );
            self.upload_volume_grid(device, queue, &vg);
            self.vol_uploaded_field = Some(post.viz.volume.field);
        }
        if need_iso {
            let mut verts = Vec::new();
            for (idx, layer) in post.viz.iso.layers.iter().enumerate() {
                if !layer.enabled { continue; }
                let iso_g = Self::get_or_build_field_grid(
                    &primary_grid, primary_field, &mut self.extra_grids,
                    surf, post, render_origin, layer.field,
                );
                let color_g = layer.color_by.map(|cf| {
                    Self::get_or_build_field_grid(
                        &primary_grid, primary_field, &mut self.extra_grids,
                        surf, post, render_origin, cf,
                    )
                });
                self.iso_layer_ranges[idx] = color_g.as_deref()
                    .map(|cg| [cg.min_val, cg.max_val])
                    .unwrap_or([iso_g.min_val, iso_g.max_val]);
                verts.extend_from_slice(&extract_isosurface(&iso_g, color_g.as_deref(), layer.iso_value, idx as u32));
            }
            (self.iso_vb, self.iso_vert_count) = upload_vb(device, "cfd_pv_iso_vb", &verts);
        }
        if need_stream {
            let verts = build_streamline_ribbons(
                &primary_grid, surf, &post.viz.streamlines, selected_patch,
                post.section_plane.origin, post.section_plane.normal, render_origin,
            );
            (self.stream_vb, self.stream_vert_count) = upload_vb(device, "cfd_pv_stream_vb", &verts);
        }
        if need_planes {
            let verts = build_extra_slices(&primary_grid, post);
            (self.extra_slice_vb, self.extra_slice_vert_count) = upload_vb(device, "cfd_pv_extra_slice_vb", &verts);
        }
    }

    pub fn write_uniforms(&self, queue: &wgpu::Queue, post: &PostState) {
        let mut mask = 0u32;
        if post.section_plane.enabled { mask |= 1; }
        if post.viz.streamlines.animate_pulses { mask |= 2; }
        if post.show_iso_lines { mask |= 4; }
        if post.viz.log_scale { mask |= 8; }

        let layers = &post.viz.iso.layers;
        let iso_range = |i: usize| [
            self.iso_layer_ranges[i][0], self.iso_layer_ranges[i][1],
            layers[i].opacity, if layers[i].lit_shading { 1.0 } else { 0.0 },
        ];
        let iso_tint = |i: usize| [
            srgb_f32_to_linear(layers[i].tint_rgb[0]),
            srgb_f32_to_linear(layers[i].tint_rgb[1]),
            srgb_f32_to_linear(layers[i].tint_rgb[2]),
            if layers[i].color_by.is_none() { 1.0 } else { 0.0 },
        ];
        let [s_lo, s_hi] = if post.viz.streamlines.color_by_speed {
            self.stream_speed_range
        } else { [post.min_val, post.max_val] };
        let n = Vec3::from(post.section_plane.normal).normalize_or(Vec3::Y);
        let o = post.section_plane.origin;

        let u = PostVizUniforms {
            vol_min: [self.vol_box_min[0], self.vol_box_min[1], self.vol_box_min[2], post.viz.volume.density_scale],
            vol_max: [self.vol_box_max[0], self.vol_box_max[1], self.vol_box_max[2], post.viz.volume.gamma],
            vol_params: [
                post.viz.volume.threshold_low, post.viz.volume.threshold_high,
                post.viz.volume.step_count as f32, preset_id(post.viz.volume.preset),
            ],
            iso_ranges_0: iso_range(0), iso_ranges_1: iso_range(1), iso_ranges_2: iso_range(2),
            iso_tint_0: iso_tint(0), iso_tint_1: iso_tint(1), iso_tint_2: iso_tint(2),
            stream_params: [s_lo, s_hi, post.viz.anim.time_s, post.viz.streamlines.pulse_speed],
            flags: [mask, post.discrete_bands, 0, 0],
            plane_origin: [o[0], o[1], o[2], post.min_val],
            plane_normal: [n.x, n.y, n.z, post.max_val],
        };
        queue.write_buffer(&self.uniform_buf, 0, bytemuck::bytes_of(&u));
    }

    pub fn has_enabled_geometry(&self) -> bool {
        (self.extra_slice_enabled && self.extra_slice_vert_count > 0)
            || (self.iso_enabled && self.iso_vert_count > 0)
            || (self.stream_enabled && self.stream_vert_count > 0)
            || self.vol_enabled
    }

    pub fn render<'a>(&'a self, pass: &mut wgpu::RenderPass<'a>, frame_bg: &'a wgpu::BindGroup) {
        if !self.has_enabled_geometry() { return; }
        pass.set_bind_group(0, frame_bg, &[]);
        pass.set_bind_group(1, &self.bind_group, &[]);

        let draw_opt = |pass: &mut wgpu::RenderPass<'a>, pipe: &'a wgpu::RenderPipeline, vb: &'a Option<wgpu::Buffer>, n: u32| {
            if let Some(buf) = vb {
                if n > 0 {
                    pass.set_pipeline(pipe);
                    pass.set_vertex_buffer(0, buf.slice(..));
                    pass.draw(0..n, 0..1);
                }
            }
        };
        // Render opaque/pulsing streamlines BEFORE translucent slices, isosurfaces, and volume raymarch.
        if self.stream_enabled { draw_opt(pass, &self.stream_pipeline, &self.stream_vb, self.stream_vert_count); }
        if self.extra_slice_enabled { draw_opt(pass, &self.extra_slice_pipeline, &self.extra_slice_vb, self.extra_slice_vert_count); }
        if self.iso_enabled { draw_opt(pass, &self.iso_pipeline, &self.iso_vb, self.iso_vert_count); }
        if self.vol_enabled {
            pass.set_pipeline(&self.vol_pipeline);
            pass.set_vertex_buffer(0, self.vol_box_vb.slice(..));
            pass.draw(0..36, 0..1);
            if self.vol_bounds_wire {
                pass.set_pipeline(&self.bounds_wire_pipeline);
                pass.set_vertex_buffer(0, self.vol_wire_vb.slice(..));
                pass.draw(0..24, 0..1);
            }
        }
    }

    pub fn volume_grid(&self) -> Option<Arc<VolumeGrid3D>> {
        self.grid.as_ref().map(Arc::clone)
    }
}

fn upload_vb<T: Pod>(device: &wgpu::Device, label: &str, verts: &[T]) -> (Option<wgpu::Buffer>, u32) {
    if verts.is_empty() {
        return (None, 0);
    }
    let buf = device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
        label: Some(label),
        contents: bytemuck::cast_slice(verts),
        usage: wgpu::BufferUsages::VERTEX,
    });
    (Some(buf), verts.len() as u32)
}

fn build_extra_slices(grid: &VolumeGrid3D, post: &PostState) -> Vec<ExtraSliceVertGpu> {
    let span = grid.span();
    let mut verts = Vec::new();
    const SUBDIV: usize = 24;
    let inv = 1.0 / SUBDIV as f32;

    for plane_idx in 1..=2 {
        let plane = &post.viz.planes[plane_idx];
        if !plane.enabled { continue; }
        let c = Vec3::from(plane.origin);
        let n = Vec3::from(plane.normal).normalize_or(Vec3::Y);
        let ref_u = if n.y.abs() > 0.9 { Vec3::Z } else { Vec3::Y };
        let r = n.cross(ref_u).normalize_or(Vec3::X);
        let u_axis = r.cross(n).normalize_or(Vec3::Z);
        let hw = if n.x.abs() > 0.8 { span[2] * 0.48 } else { span[0] * 0.48 };
        let hh = if n.y.abs() > 0.8 { span[2] * 0.48 } else { span[1] * 0.48 };
        let flags_f = (plane_idx as f32) * 2.0 + if plane.show_contours { 1.0 } else { 0.0 };

        let make_vert = |su: f32, sv: f32| -> ExtraSliceVertGpu {
            let p = c + r * ((su * 2.0 - 1.0) * hw) + u_axis * ((sv * 2.0 - 1.0) * hh);
            ExtraSliceVertGpu {
                pos: p.to_array(),
                scalar: grid.sample_scalar_trilinear(p.to_array()),
                uv: [su, sv],
                opacity: plane.opacity,
                flags_f,
            }
        };

        verts.reserve(SUBDIV * SUBDIV * 6);
        for j in 0..SUBDIV {
            let (sv0, sv1) = (j as f32 * inv, (j + 1) as f32 * inv);
            for i in 0..SUBDIV {
                let (su0, su1) = (i as f32 * inv, (i + 1) as f32 * inv);
                let (v00, v10) = (make_vert(su0, sv0), make_vert(su1, sv0));
                let (v11, v01) = (make_vert(su1, sv1), make_vert(su0, sv1));
                verts.extend_from_slice(&[v00, v10, v11, v00, v11, v01]);
            }
        }
    }
    verts
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gpu_struct_sizes_and_unit_box_winding() {
        assert_eq!(std::mem::size_of::<PostVizUniforms>(), 208);
        assert_eq!(std::mem::size_of::<ExtraSliceVertGpu>(), 32);
        assert_eq!(std::mem::size_of::<BoxVertGpu>(), 12);

        let verts = build_unit_box_verts();
        let center = Vec3::splat(0.5);
        for tri in verts.chunks_exact(3) {
            let p0 = Vec3::from(tri[0].unit_pos);
            let p1 = Vec3::from(tri[1].unit_pos);
            let p2 = Vec3::from(tri[2].unit_pos);
            let n = (p1 - p0).cross(p2 - p0);
            assert!(n.dot((p0 + p1 + p2) / 3.0 - center) > 0.0);
        }
    }
}
