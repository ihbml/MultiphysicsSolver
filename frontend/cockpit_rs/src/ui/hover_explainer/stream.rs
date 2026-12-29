use std::{io, sync::Arc};

use egui::{vec2, Color32, ColorImage, Context, TextureHandle, TextureId, TextureOptions, Vec2};

/// Largest frame accepted by `StreamSlot`, in pixels (128 KiB of RGBA).
pub const MAX_FRAME: [usize; 2] = [256, 128];

/// Streaming frame provider (GIF, WebP, or sprite-strip reader). Must not retain decoded frames.
pub trait FrameSource {
    fn size(&self) -> [usize; 2];
    fn frame_count(&self) -> u32;
    fn fps(&self) -> f32;
    /// Overwrite `out` (already allocated to `size()`) with frame `index`.
    fn read_frame(&mut self, index: u32, out: &mut ColorImage) -> io::Result<()>;
}

struct LiveStream {
    source: Box<dyn FrameSource>,
    texture: TextureHandle,
    pixels: Arc<ColorImage>,
    shown: u32,
}

/// Holds at most one GPU texture and one reusable RGBA frame buffer while open, and 0 B when closed.
#[derive(Default)]
pub struct StreamSlot(Option<Box<LiveStream>>);

impl StreamSlot {
    /// Returns `true` when no texture or frame buffer is retained.
    pub fn is_empty(&self) -> bool {
        self.0.is_none()
    }

    /// Upload frame 0 and keep the slot live. Leaves the slot empty if the source is invalid.
    pub fn open(&mut self, ctx: &Context, mut source: Box<dyn FrameSource>) -> Option<()> {
        self.close();
        let size = source.size();
        let fits = (1..=MAX_FRAME[0]).contains(&size[0]) && (1..=MAX_FRAME[1]).contains(&size[1]);
        let fps = source.fps();
        if !fits || source.frame_count() == 0 || !fps.is_finite() || fps <= 0.0 {
            return None;
        }
        let mut image = ColorImage::new(size, Color32::TRANSPARENT);
        source.read_frame(0, &mut image).ok()?;
        let pixels = Arc::new(image);
        let texture =
            ctx.load_texture("cfd_hover_explainer", Arc::clone(&pixels), TextureOptions::LINEAR);
        self.0 = Some(Box::new(LiveStream {
            source,
            texture,
            pixels,
            shown: 0,
        }));
        Some(())
    }

    /// Return the current texture, uploading the next frame in-place when due.
    pub fn frame(&mut self, elapsed: f64) -> Option<(TextureId, Vec2)> {
        let live = self.0.as_deref_mut()?;
        let count = live.source.frame_count();
        if count > 1 {
            let due = (elapsed.max(0.0) * f64::from(live.source.fps())) as u64 % u64::from(count);
            let due = due as u32;
            if due != live.shown {
                live.shown = due;
                // Reuse the existing RGBA buffer once the renderer drops the prior frame's Arc.
                let pixels = Arc::make_mut(&mut live.pixels);
                if live.source.read_frame(live.shown, pixels).is_ok() {
                    // Use set_partial (not set) to avoid reallocating the GPU texture per frame.
                    live.texture
                        .set_partial([0, 0], Arc::clone(&live.pixels), TextureOptions::LINEAR);
                }
            }
        }
        let [w, h] = live.texture.size();
        Some((live.texture.id(), vec2(w as f32, h as f32)))
    }

    /// Drop the texture handle, RGBA buffer, and source. egui releases GPU memory end of frame.
    pub fn close(&mut self) {
        self.0 = None;
    }
}
