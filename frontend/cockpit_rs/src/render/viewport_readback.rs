//! Offscreen GPU readback helpers: `R32Uint` 1-pixel patch picking and RGBA8 / PNG export.

use std::path::Path;

use eframe::wgpu;

use crate::render::targets::{Targets, COLOR_FORMAT};

const BLIT_WGSL: &str = r#"
@group(0) @binding(0) var src_tex: texture_2d<f32>;

@vertex
fn vs_blit(@builtin(vertex_index) vid: u32) -> @builtin(position) vec4<f32> {
    let x = f32(i32(vid & 1u) * 4 - 1);
    let y = f32(i32(vid >> 1u) * 4 - 1);
    return vec4<f32>(x, y, 0.0, 1.0);
}

@fragment
fn fs_blit(@builtin(position) pos: vec4<f32>) -> @location(0) vec4<f32> {
    return textureLoad(src_tex, vec2<i32>(pos.xy), 0);
}
"#;

/// Encodes and runs the `R32Uint` GPU picking pass and reads back the clicked `face_group_id`.
#[allow(clippy::too_many_arguments)]
pub fn pick_pixel_impl(
    device: &wgpu::Device,
    queue: &wgpu::Queue,
    targets: &Targets,
    pick_staging: &wgpu::Buffer,
    pick_pipeline: &wgpu::RenderPipeline,
    frame_bg: &wgpu::BindGroup,
    surf_bg: &wgpu::BindGroup,
    vertex_draw_count: u32,
    px: u32,
    py: u32,
) -> Option<u32> {
    if px >= targets.width || py >= targets.height {
        return None;
    }

    let mut enc = device.create_command_encoder(&wgpu::CommandEncoderDescriptor {
        label: Some("cfd_pick_encoder"),
    });
    {
        let mut pass = enc.begin_render_pass(&wgpu::RenderPassDescriptor {
            label: Some("cfd_pick_pass"),
            color_attachments: &[Some(wgpu::RenderPassColorAttachment {
                view: &targets.pick_view,
                resolve_target: None,
                ops: wgpu::Operations {
                    load: wgpu::LoadOp::Clear(wgpu::Color::TRANSPARENT),
                    store: wgpu::StoreOp::Store,
                },
            })],
            depth_stencil_attachment: Some(wgpu::RenderPassDepthStencilAttachment {
                view: &targets.pick_depth_view,
                depth_ops: Some(wgpu::Operations {
                    load: wgpu::LoadOp::Clear(0.0),
                    store: wgpu::StoreOp::Store,
                }),
                stencil_ops: None,
            }),
            timestamp_writes: None,
            occlusion_query_set: None,
        });
        pass.set_pipeline(pick_pipeline);
        pass.set_bind_group(0, frame_bg, &[]);
        pass.set_bind_group(1, surf_bg, &[]);
        pass.draw(0..vertex_draw_count, 0..1);
    }

    enc.copy_texture_to_buffer(
        wgpu::TexelCopyTextureInfo {
            texture: &targets.pick_tex,
            mip_level: 0,
            origin: wgpu::Origin3d { x: px, y: py, z: 0 },
            aspect: wgpu::TextureAspect::All,
        },
        wgpu::TexelCopyBufferInfo {
            buffer: pick_staging,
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

    let slice = pick_staging.slice(0..4);
    let (tx, rx) = std::sync::mpsc::channel();
    slice.map_async(wgpu::MapMode::Read, move |res| {
        let _ = tx.send(res);
    });
    device.poll(wgpu::Maintain::Wait);
    let mapped_ok = rx.recv().ok().and_then(Result::ok).is_some();
    if mapped_ok {
        let data = slice.get_mapped_range();
        let raw = u32::from_le_bytes(data[0..4].try_into().unwrap());
        drop(data);
        pick_staging.unmap();
        if raw == 0 { None } else { Some(raw - 1) }
    } else {
        None
    }
}

/// Copies `targets._color_tex` into a tightly packed RGBA8 buffer (`width * height * 4`).
/// Falls back to a fullscreen `textureLoad` blit when `targets._color_tex` lacks `COPY_SRC`.
pub fn read_color_texture_rgba(
    device: &wgpu::Device,
    queue: &wgpu::Queue,
    targets: &Targets,
) -> Result<(u32, u32, Vec<u8>), String> {
    let w = targets.width;
    let h = targets.height;
    if w == 0 || h == 0 {
        return Err("viewport target has zero dimensions".into());
    }

    let unpadded_bpr = w
        .checked_mul(4)
        .ok_or_else(|| "viewport row stride overflow".to_string())?;
    let align = wgpu::COPY_BYTES_PER_ROW_ALIGNMENT;
    let padded_bpr = unpadded_bpr.div_ceil(align) * align;
    let total_bytes = u64::from(padded_bpr)
        .checked_mul(u64::from(h))
        .ok_or_else(|| "viewport readback size overflow".to_string())?;

    let staging = device.create_buffer(&wgpu::BufferDescriptor {
        label: Some("cfd_vp_color_readback"),
        size: total_bytes,
        usage: wgpu::BufferUsages::COPY_DST | wgpu::BufferUsages::MAP_READ,
        mapped_at_creation: false,
    });

    let mut enc = device.create_command_encoder(&wgpu::CommandEncoderDescriptor {
        label: Some("cfd_vp_readback_encoder"),
    });

    let (owned_tex, read_fmt) =
        if targets._color_tex.usage().contains(wgpu::TextureUsages::COPY_SRC) {
            (None, COLOR_FORMAT)
        } else {
            let tmp = blit_color_to_copy_src(device, &mut enc, &targets.color_view, w, h);
            (Some(tmp), wgpu::TextureFormat::Rgba8UnormSrgb)
        };
    let src_tex = owned_tex.as_ref().unwrap_or(&targets._color_tex);

    enc.copy_texture_to_buffer(
        wgpu::TexelCopyTextureInfo {
            texture: src_tex,
            mip_level: 0,
            origin: wgpu::Origin3d::ZERO,
            aspect: wgpu::TextureAspect::All,
        },
        wgpu::TexelCopyBufferInfo {
            buffer: &staging,
            layout: wgpu::TexelCopyBufferLayout {
                offset: 0,
                bytes_per_row: Some(padded_bpr),
                rows_per_image: Some(h),
            },
        },
        wgpu::Extent3d {
            width: w,
            height: h,
            depth_or_array_layers: 1,
        },
    );
    queue.submit(std::iter::once(enc.finish()));

    let slice = staging.slice(..);
    let (tx, rx) = std::sync::mpsc::channel();
    slice.map_async(wgpu::MapMode::Read, move |res| {
        let _ = tx.send(res);
    });
    device.poll(wgpu::Maintain::Wait);
    let map_res = rx
        .recv()
        .map_err(|e| format!("readback channel closed: {e}"))?;
    map_res.map_err(|e| format!("readback buffer map failed: {e}"))?;

    let mapped = slice.get_mapped_range();
    let mut rgba = Vec::with_capacity((unpadded_bpr as usize) * (h as usize));
    for row in 0..(h as usize) {
        let start = row * (padded_bpr as usize);
        let end = start + (unpadded_bpr as usize);
        rgba.extend_from_slice(&mapped[start..end]);
    }
    drop(mapped);
    staging.unmap();

    if matches!(
        read_fmt,
        wgpu::TextureFormat::Bgra8Unorm | wgpu::TextureFormat::Bgra8UnormSrgb
    ) {
        for px in rgba.chunks_exact_mut(4) {
            px.swap(0, 2);
        }
    }

    Ok((w, h, rgba))
}

fn blit_color_to_copy_src(
    device: &wgpu::Device,
    enc: &mut wgpu::CommandEncoder,
    src_view: &wgpu::TextureView,
    width: u32,
    height: u32,
) -> wgpu::Texture {
    let dst_format = wgpu::TextureFormat::Rgba8UnormSrgb;
    let dst_tex = device.create_texture(&wgpu::TextureDescriptor {
        label: Some("cfd_vp_readback_blit_tex"),
        size: wgpu::Extent3d { width, height, depth_or_array_layers: 1 },
        mip_level_count: 1,
        sample_count: 1,
        dimension: wgpu::TextureDimension::D2,
        format: dst_format,
        usage: wgpu::TextureUsages::RENDER_ATTACHMENT | wgpu::TextureUsages::COPY_SRC,
        view_formats: &[],
    });
    let dst_view = dst_tex.create_view(&wgpu::TextureViewDescriptor::default());

    let shader = device.create_shader_module(wgpu::ShaderModuleDescriptor {
        label: Some("cfd_vp_readback_blit_shader"),
        source: wgpu::ShaderSource::Wgsl(BLIT_WGSL.into()),
    });
    let bgl = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
        label: Some("cfd_vp_readback_blit_bgl"),
        entries: &[wgpu::BindGroupLayoutEntry {
            binding: 0,
            visibility: wgpu::ShaderStages::FRAGMENT,
            ty: wgpu::BindingType::Texture {
                sample_type: wgpu::TextureSampleType::Float { filterable: false },
                view_dimension: wgpu::TextureViewDimension::D2,
                multisampled: false,
            },
            count: None,
        }],
    });
    let bg = device.create_bind_group(&wgpu::BindGroupDescriptor {
        label: Some("cfd_vp_readback_blit_bg"),
        layout: &bgl,
        entries: &[wgpu::BindGroupEntry {
            binding: 0,
            resource: wgpu::BindingResource::TextureView(src_view),
        }],
    });
    let layout = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
        label: Some("cfd_vp_readback_blit_layout"),
        bind_group_layouts: &[&bgl],
        push_constant_ranges: &[],
    });
    let pipeline = device.create_render_pipeline(&wgpu::RenderPipelineDescriptor {
        label: Some("cfd_vp_readback_blit_pipe"),
        layout: Some(&layout),
        vertex: wgpu::VertexState {
            module: &shader,
            entry_point: Some("vs_blit"),
            compilation_options: Default::default(),
            buffers: &[],
        },
        primitive: wgpu::PrimitiveState::default(),
        depth_stencil: None,
        multisample: wgpu::MultisampleState::default(),
        fragment: Some(wgpu::FragmentState {
            module: &shader,
            entry_point: Some("fs_blit"),
            compilation_options: Default::default(),
            targets: &[Some(dst_format.into())],
        }),
        multiview: None,
        cache: None,
    });

    {
        let mut pass = enc.begin_render_pass(&wgpu::RenderPassDescriptor {
            label: Some("cfd_vp_readback_blit_pass"),
            color_attachments: &[Some(wgpu::RenderPassColorAttachment {
                view: &dst_view,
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
        pass.set_pipeline(&pipeline);
        pass.set_bind_group(0, &bg, &[]);
        pass.draw(0..3, 0..1);
    }
    dst_tex
}

/// Encodes tightly packed RGBA8 pixels into PNG bytes.
pub fn encode_png_rgba(width: u32, height: u32, rgba: &[u8]) -> Result<Vec<u8>, String> {
    if width == 0 || height == 0 {
        return Err("cannot encode empty PNG image".into());
    }
    let expected = (width as usize)
        .checked_mul(height as usize)
        .and_then(|n| n.checked_mul(4))
        .ok_or_else(|| "PNG image dimensions overflow".to_string())?;
    if rgba.len() != expected {
        return Err(format!("expected {expected} RGBA bytes, got {}", rgba.len()));
    }
    let mut out = Vec::new();
    {
        let mut encoder = png::Encoder::new(&mut out, width, height);
        encoder.set_color(png::ColorType::Rgba);
        encoder.set_depth(png::BitDepth::Eight);
        let mut writer = encoder.write_header().map_err(|e| e.to_string())?;
        writer.write_image_data(rgba).map_err(|e| e.to_string())?;
    }
    Ok(out)
}

/// Reads back the viewport color target and saves it as an RGBA8 PNG file.
pub fn export_color_texture_png(
    device: &wgpu::Device,
    queue: &wgpu::Queue,
    targets: &Targets,
    path: &Path,
) -> Result<(), String> {
    let (w, h, rgba) = read_color_texture_rgba(device, queue, targets)?;
    let bytes = encode_png_rgba(w, h, &rgba)?;
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent).map_err(|e| e.to_string())?;
        }
    }
    std::fs::write(path, bytes).map_err(|e| e.to_string())?;
    Ok(())
}
