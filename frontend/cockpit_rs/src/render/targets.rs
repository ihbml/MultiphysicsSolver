//! Offscreen MSAA color, Reverse-Z depth, and `R32Uint` GPU picking render targets.

use eframe::wgpu;

pub const COLOR_FORMAT: wgpu::TextureFormat = wgpu::TextureFormat::Rgba8UnormSrgb;
pub const DEPTH_FORMAT: wgpu::TextureFormat = wgpu::TextureFormat::Depth32Float;
pub const PICK_FORMAT: wgpu::TextureFormat = wgpu::TextureFormat::R32Uint;
pub const MSAA_SAMPLES: u32 = 4;

pub struct Targets {
    pub width: u32,
    pub height: u32,
    pub _color_tex: wgpu::Texture,
    pub color_view: wgpu::TextureView,
    pub _msaa_color_tex: wgpu::Texture,
    pub msaa_color_view: wgpu::TextureView,
    pub _depth_tex: wgpu::Texture,
    pub depth_view: wgpu::TextureView,
    pub pick_tex: wgpu::Texture,
    pub pick_view: wgpu::TextureView,
    pub _pick_depth_tex: wgpu::Texture,
    pub pick_depth_view: wgpu::TextureView,
}

impl Targets {
    pub fn new(device: &wgpu::Device, width: u32, height: u32) -> Self {
        let w = width.max(1);
        let h = height.max(1);
        let size = wgpu::Extent3d {
            width: w,
            height: h,
            depth_or_array_layers: 1,
        };
        let color_tex = device.create_texture(&wgpu::TextureDescriptor {
            label: Some("cfd_vp_color"),
            size,
            mip_level_count: 1,
            sample_count: 1,
            dimension: wgpu::TextureDimension::D2,
            format: COLOR_FORMAT,
            usage: wgpu::TextureUsages::RENDER_ATTACHMENT
                | wgpu::TextureUsages::TEXTURE_BINDING
                | wgpu::TextureUsages::COPY_SRC,
            view_formats: &[],
        });
        let color_view = color_tex.create_view(&wgpu::TextureViewDescriptor::default());

        let msaa_color_tex = device.create_texture(&wgpu::TextureDescriptor {
            label: Some("cfd_vp_color_msaa4"),
            size,
            mip_level_count: 1,
            sample_count: MSAA_SAMPLES,
            dimension: wgpu::TextureDimension::D2,
            format: COLOR_FORMAT,
            usage: wgpu::TextureUsages::RENDER_ATTACHMENT,
            view_formats: &[],
        });
        let msaa_color_view = msaa_color_tex.create_view(&wgpu::TextureViewDescriptor::default());

        let depth_tex = device.create_texture(&wgpu::TextureDescriptor {
            label: Some("cfd_vp_depth_revz"),
            size,
            mip_level_count: 1,
            sample_count: MSAA_SAMPLES,
            dimension: wgpu::TextureDimension::D2,
            format: DEPTH_FORMAT,
            usage: wgpu::TextureUsages::RENDER_ATTACHMENT,
            view_formats: &[],
        });
        let depth_view = depth_tex.create_view(&wgpu::TextureViewDescriptor::default());

        let pick_tex = device.create_texture(&wgpu::TextureDescriptor {
            label: Some("cfd_vp_pick_r32u"),
            size,
            mip_level_count: 1,
            sample_count: 1,
            dimension: wgpu::TextureDimension::D2,
            format: PICK_FORMAT,
            usage: wgpu::TextureUsages::RENDER_ATTACHMENT | wgpu::TextureUsages::COPY_SRC,
            view_formats: &[],
        });
        let pick_view = pick_tex.create_view(&wgpu::TextureViewDescriptor::default());

        let pick_depth_tex = device.create_texture(&wgpu::TextureDescriptor {
            label: Some("cfd_vp_pick_depth"),
            size,
            mip_level_count: 1,
            sample_count: 1,
            dimension: wgpu::TextureDimension::D2,
            format: DEPTH_FORMAT,
            usage: wgpu::TextureUsages::RENDER_ATTACHMENT,
            view_formats: &[],
        });
        let pick_depth_view = pick_depth_tex.create_view(&wgpu::TextureViewDescriptor::default());

        Self {
            width: w,
            height: h,
            _color_tex: color_tex,
            color_view,
            _msaa_color_tex: msaa_color_tex,
            msaa_color_view,
            _depth_tex: depth_tex,
            depth_view,
            pick_tex,
            pick_view,
            _pick_depth_tex: pick_depth_tex,
            pick_depth_view,
        }
    }
}
