//! Resource-saving hover explainer tooltip: bare `Order::Tooltip` layer, zero idle repaints,
//! cached `Arc<Galley>` text, single reusable polyline scratch buffer, and streaming texture eviction.

pub mod catalog;
pub mod scenes;
pub mod stream;

use std::sync::Arc;
use std::time::Duration;
use egui::{
    pos2, vec2, Align, Color32, Context, CornerRadius, FontId, Galley, Id, Key, LayerId,
    Modifiers, Order, Pos2, Rect, Response, Stroke, StrokeKind, Vec2,
};
use crate::ui::theme::CockpitThemeId;

pub use catalog::{find_explainer_idx, ExplainerModel, ExplainerSolver, EXPLAINER_CATALOG};
pub use scenes::{AnimKind, ExplainerPalette, SCENE_SIZE, SCRATCH_CAP};
pub use stream::{FrameSource, StreamSlot, MAX_FRAME};

/// Hover-intent delay in seconds before opening from a cold state.
pub const DWELL: f64 = 0.220;
/// Window in seconds after close during which hovering another row re-opens immediately.
pub const WARM: f64 = 0.300;
/// Animation tick interval in seconds (~27.8 FPS).
pub const TICK: f64 = 0.036;
const PERIOD: f64 = 6.0;
const POSTER: f32 = 0.36;
const PAD: f32 = 10.0;
const SLACK: f64 = 0.002;

struct CachedGalleys {
    key: (usize, CockpitThemeId),
    title: Arc<Galley>, category: Arc<Galley>, badge: Arc<Galley>, equation: Arc<Galley>,
    when: Arc<Galley>, cap_left: Arc<Galley>, cap_y: Arc<Galley>, cap_x: Arc<Galley>,
}

/// Persistent hover debounce, phase clock, cached galleys, scratch buffer, and stream slot.
pub struct HoverExplainerState {
    candidate: Option<usize>, candidate_anchor: Option<Pos2>, pending: Option<(usize, f64)>,
    open: Option<usize>, opened_at: f64, closed_at: f64, anchor: Option<Pos2>,
    pinned: bool, tick: u64, scratch: Vec<Pos2>, stream: StreamSlot, galleys: Option<CachedGalleys>,
}

impl Default for HoverExplainerState {
    fn default() -> Self {
        Self {
            candidate: None, candidate_anchor: None, pending: None, open: None,
            opened_at: 0.0, closed_at: f64::NEG_INFINITY, anchor: None, pinned: false,
            tick: 0, scratch: Vec::with_capacity(SCRATCH_CAP), stream: StreamSlot::default(),
            galleys: None,
        }
    }
}

impl HoverExplainerState {
    pub fn is_open(&self) -> bool { self.open.is_some() }
    pub fn open_id(&self) -> Option<usize> { self.open }
    pub fn is_pinned(&self) -> bool { self.pinned }

    /// Report a hoverable or focused row. Alt+click pins the explainer at the interaction point.
    pub fn hover(&mut self, id: usize, resp: &Response) {
        if id >= EXPLAINER_CATALOG.len() { return; }
        if resp.hovered() || resp.has_focus() {
            self.candidate = Some(id);
            self.candidate_anchor = if resp.hovered() { None } else { Some(resp.rect.center()) };
        }
        if resp.clicked() && resp.ctx.input(|i| i.modifiers.alt) {
            self.pin(id, resp.interact_pointer_pos().unwrap_or_else(|| resp.rect.center()));
        }
    }

    /// Resolve a catalog key or module alias before registering hover.
    pub fn hover_key(&mut self, key: &str, resp: &Response) {
        if let Some(id) = find_explainer_idx(key) { self.hover(id, resp); }
    }

    /// Pin an explainer open independent of pointer motion until closed or Esc.
    pub fn pin(&mut self, id: usize, pos: Pos2) {
        if id >= EXPLAINER_CATALOG.len() { return; }
        if self.open != Some(id) { self.stream.close(); }
        (self.pending, self.open, self.anchor, self.pinned, self.tick) = (None, Some(id), Some(pos), true, 0);
    }

    /// Deterministically open and pin an explainer for automated `--hover-demo` captures.
    pub fn force_open_for_demo(&mut self, id: usize, anchor: Pos2) {
        if id >= EXPLAINER_CATALOG.len() { return; }
        self.stream.close();
        (self.pending, self.open, self.opened_at, self.anchor, self.pinned, self.tick) =
            (None, Some(id), 0.0, Some(anchor), true, 18);
    }

    /// Consume `Esc` to dismiss an open or pending explainer before modals process it.
    pub fn handle_escape(&mut self, ctx: &Context) -> bool {
        if (self.is_open() || self.pending.is_some())
            && ctx.input_mut(|i| i.consume_key(Modifiers::NONE, Key::Escape))
        {
            self.close();
            return true;
        }
        false
    }

    /// Drop open/pending/pinned state and immediately evict any streamed GPU texture.
    pub fn close(&mut self) {
        (self.candidate, self.candidate_anchor, self.pending, self.open, self.anchor, self.pinned, self.tick) =
            (None, None, None, None, None, false, 0);
        self.stream.close();
    }

    /// Pure state transition returning the next wake delay, or `None` for zero idle CPU.
    pub fn advance(&mut self, now: f64, cursor: Option<Pos2>, focused: bool, any_down: bool, reduced_motion: bool) -> Option<Duration> {
        let (cand, cand_anchor) = (self.candidate.take(), self.candidate_anchor.take());
        if self.pinned {
            if self.open.is_none() { self.pinned = false; return None; }
            if self.anchor.is_none() { self.anchor = cursor.or(cand_anchor).or(Some(pos2(24.0, 24.0))); }
            return if !focused || reduced_motion { None } else { Some(self.next_tick(now)) };
        }
        if !focused || any_down { self.close(); return None; }
        let Some(id) = cand else {
            if self.open.is_some() { self.closed_at = now; }
            (self.pending, self.open, self.anchor, self.tick) = (None, None, None, 0);
            self.stream.close();
            return None;
        };
        if self.open != Some(id) {
            let warm = self.open.is_some() || (now - self.closed_at) < WARM;
            let since = self.pending.filter(|p| p.0 == id).map_or(now, |p| p.1);
            if !warm && (now - since + SLACK) < DWELL {
                self.pending = Some((id, since));
                return Some(Duration::from_secs_f64((DWELL - (now - since)).max(1e-3)));
            }
            (self.pending, self.open, self.opened_at, self.tick) = (None, Some(id), now, 0);
            self.stream.close();
            self.anchor = cursor.or(cand_anchor).or(self.anchor);
        } else if self.anchor.is_none() {
            self.anchor = cursor.or(cand_anchor);
        }
        if reduced_motion { None } else { Some(self.next_tick(now)) }
    }

    fn next_tick(&mut self, now: f64) -> Duration {
        let elapsed = (now - self.opened_at).max(0.0);
        self.tick = ((elapsed + SLACK) / TICK) as u64;
        Duration::from_secs_f64(((self.tick + 1) as f64 * TICK - elapsed).max(1e-3))
    }

    /// Drive debounce, repaint scheduling, streaming, and bare tooltip layer painting once per frame.
    pub fn show(&mut self, ctx: &Context, theme_id: CockpitThemeId, reduced_motion: bool) {
        let (now, focused, cursor, any_down, predicted_dt) = ctx.input(|i| {
            (i.time, i.focused, i.pointer.latest_pos(), i.pointer.any_down(), i.predicted_dt)
        });
        let prev_open = self.open;
        if let Some(delay) = self.advance(now, cursor, focused, any_down, reduced_motion) {
            let comp = delay + Duration::from_secs_f32((0.5 * predicted_dt).max(0.0));
            ctx.request_repaint_after(comp.max(Duration::from_millis(1)));
        }
        let (Some(id), Some(anchor)) = (self.open, self.anchor) else { return; };
        let model = &EXPLAINER_CATALOG[id];
        if prev_open != Some(id) {
            if let Some(source) = model.asset.and_then(|open| open()) { self.stream.open(ctx, source); }
        }
        let pal = ExplainerPalette::from_theme(&theme_id.tokens());
        self.ensure_galleys(ctx, id, theme_id, model, &pal);
        self.paint_tooltip(ctx, model, &pal, anchor, reduced_motion);
    }

    fn ensure_galleys(&mut self, ctx: &Context, id: usize, theme_id: CockpitThemeId, m: &ExplainerModel, pal: &ExplainerPalette) {
        if self.galleys.as_ref().is_some_and(|g| g.key == (id, theme_id)) { return; }
        let (w, [cap_l, cap_y, cap_x], lf) = (SCENE_SIZE.x, m.kind.labels(), FontId::proportional(9.5));
        self.galleys = Some(ctx.fonts(|f| {
            let badge = f.layout_no_wrap(m.solver.label().into(), FontId::proportional(10.0), pal.badge_fg);
            let cat_wrap = (w - badge.size().x - 18.0).max(40.0);
            CachedGalleys {
                key: (id, theme_id),
                title: f.layout(m.title.into(), FontId::proportional(14.0), pal.text, w),
                category: f.layout(m.category.into(), FontId::proportional(10.5), pal.muted, cat_wrap),
                badge,
                equation: f.layout(m.equation.into(), FontId::monospace(10.5), pal.text, w),
                when: f.layout(m.when.into(), FontId::proportional(11.5), pal.text, w),
                cap_left: f.layout_no_wrap(cap_l.into(), lf.clone(), pal.muted),
                cap_y: f.layout_no_wrap(cap_y.into(), lf.clone(), pal.muted),
                cap_x: f.layout_no_wrap(cap_x.into(), lf, pal.muted),
            }
        }));
    }

    fn paint_tooltip(&mut self, ctx: &Context, m: &ExplainerModel, pal: &ExplainerPalette, anchor: Pos2, reduced: bool) {
        let Some(g) = self.galleys.as_ref() else { return };
        let p = ctx.layer_painter(LayerId::new(Order::Tooltip, Id::new("cfd_hover_explainer")));
        let w = SCENE_SIZE.x;
        let head = g.title.size().y + 3.0 + g.category.size().y.max(g.badge.size().y + 4.0) + 8.0;
        let size = vec2(w + 2.0 * PAD, head + SCENE_SIZE.y + 8.0 + g.equation.size().y + 5.0 + g.when.size().y + 2.0 * PAD);
        let rect = auto_place_tooltip_rect(anchor, size, ctx.screen_rect());
        p.rect_filled(rect, CornerRadius::same(2), pal.bg);
        p.rect_stroke(rect, CornerRadius::same(2), Stroke::new(1.0_f32, pal.border), StrokeKind::Inside);

        let o = rect.min + vec2(PAD, PAD);
        let row_y = o.y + g.title.size().y + 3.0;
        p.galley(o, Arc::clone(&g.title), pal.text);
        p.galley(pos2(o.x, row_y + 2.0), Arc::clone(&g.category), pal.muted);
        let badge_fill = match m.solver {
            ExplainerSolver::Native => pal.badge_native,
            ExplainerSolver::OpenFoam => pal.badge_foam,
            ExplainerSolver::Export => pal.badge_export,
        };
        let chip = Rect::from_min_size(pos2(o.x + w - g.badge.size().x - 10.0, row_y), g.badge.size() + vec2(10.0, 4.0));
        p.rect_filled(chip, CornerRadius::same(2), badge_fill);
        p.galley(chip.min + vec2(5.0, 2.0), Arc::clone(&g.badge), pal.badge_fg);

        let scene = Rect::from_min_size(pos2(o.x, o.y + head), SCENE_SIZE);
        p.rect_filled(scene, CornerRadius::same(2), pal.inset);
        let elapsed = self.tick as f64 * TICK;
        if let Some((tex, px)) = self.stream.frame(elapsed) {
            let at = Rect::from_center_size(scene.center(), px * (scene.width() / px.x).min(scene.height() / px.y));
            p.image(tex, at, Rect::from_min_size(Pos2::ZERO, Vec2::splat(1.0)), Color32::WHITE);
        } else {
            let phase = if reduced { POSTER } else { (elapsed / PERIOD).fract() as f32 };
            scenes::draw_scene(&p.with_clip_rect(scene), scene.min, pal, m.kind, phase, &mut self.scratch);
            for (gal, (x, y, align)) in [(&g.cap_left, scenes::LABEL_ANCHORS[0]), (&g.cap_y, scenes::LABEL_ANCHORS[1]), (&g.cap_x, scenes::LABEL_ANCHORS[2])] {
                let mut pos = scene.min + vec2(x, y);
                if align.x() == Align::RIGHT { pos.x -= gal.size().x; }
                if align.y() == Align::BOTTOM { pos.y -= gal.size().y; }
                p.galley(pos, Arc::clone(gal), pal.muted);
            }
        }
        p.rect_stroke(scene, CornerRadius::same(2), Stroke::new(1.0_f32, pal.grid), StrokeKind::Inside);
        let eq_y = scene.max.y + 8.0;
        p.galley(pos2(o.x, eq_y), Arc::clone(&g.equation), pal.text);
        p.galley(pos2(o.x, eq_y + g.equation.size().y + 5.0), Arc::clone(&g.when), pal.text);
    }
}

/// Place tooltip right/below cursor (`GAP = 16, 18`), flipping with `-8.0`, clamped by `MARGIN = 4.0`.
pub fn auto_place_tooltip_rect(cursor: Pos2, size: Vec2, screen: Rect) -> Rect {
    const GAP: Vec2 = vec2(16.0, 18.0);
    const MARGIN: f32 = 4.0;
    let fits = cursor + GAP + size - (screen.max - Vec2::splat(MARGIN));
    let x = if fits.x <= 0.0 { cursor.x + GAP.x } else { cursor.x - 8.0 - size.x };
    let y = if fits.y <= 0.0 { cursor.y + GAP.y } else { cursor.y - 8.0 - size.y };
    let (lo, hi) = (screen.min + Vec2::splat(MARGIN), screen.max - size - Vec2::splat(MARGIN));
    Rect::from_min_size(pos2(x, y).clamp(lo, hi.max(lo)), size)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io;
    use std::sync::atomic::{AtomicUsize, Ordering};
    use std::time::Instant;

    struct DummySource(Arc<AtomicUsize>);
    impl FrameSource for DummySource {
        fn size(&self) -> [usize; 2] { [16, 8] }
        fn frame_count(&self) -> u32 { 3 }
        fn fps(&self) -> f32 { 10.0 }
        fn read_frame(&mut self, index: u32, out: &mut egui::ColorImage) -> io::Result<()> {
            self.0.fetch_add(1, Ordering::Relaxed);
            let s = (index * 60) as u8;
            out.pixels.fill(Color32::from_rgb(s, 128, 255 - s));
            Ok(())
        }
    }

    #[test]
    fn debounce_warm_handoff_and_zero_repaint_idle() {
        let mut s = HoverExplainerState::default();
        assert_eq!(s.advance(1.0, None, true, false, false), None);
        s.candidate = Some(0);
        assert!(s.advance(1.0, Some(pos2(10.0, 10.0)), true, false, false).is_some() && !s.is_open());
        s.candidate = Some(0);
        assert!(s.advance(1.10, Some(pos2(10.0, 10.0)), true, false, false).is_some() && !s.is_open());
        s.candidate = Some(0);
        assert!(s.advance(1.22, Some(pos2(10.0, 10.0)), true, false, false).is_some() && s.open_id() == Some(0));
        s.candidate = Some(1);
        assert!(s.advance(1.25, Some(pos2(12.0, 20.0)), true, false, false).is_some() && s.open_id() == Some(1));
        assert!(s.advance(1.30, Some(pos2(12.0, 20.0)), true, false, false).is_none() && !s.is_open());
        s.candidate = Some(2);
        assert!(s.advance(1.45, Some(pos2(14.0, 30.0)), true, false, false).is_some() && s.open_id() == Some(2));
        assert!(s.advance(1.50, Some(pos2(14.0, 30.0)), true, false, false).is_none());
        s.candidate = Some(3);
        assert!(s.advance(2.00, Some(pos2(14.0, 30.0)), true, false, false).is_some() && !s.is_open());
        s.candidate = Some(3);
        assert!(s.advance(2.25, Some(pos2(14.0, 30.0)), true, false, true).is_none() && s.open_id() == Some(3));
        s.candidate = Some(3);
        assert!(s.advance(2.30, Some(pos2(14.0, 30.0)), true, true, false).is_none() && !s.is_open());
        s.candidate = Some(3);
        assert!(s.advance(2.35, Some(pos2(14.0, 30.0)), false, false, false).is_none() && !s.is_open());
    }

    #[test]
    fn scratch_never_reallocates() {
        let (ctx, pal) = (Context::default(), ExplainerPalette::from_theme(&CockpitThemeId::ObsidianAlertT3.tokens()));
        let mut buf = Vec::with_capacity(SCRATCH_CAP);
        let (cap0, ptr0) = (buf.capacity(), buf.as_ptr());
        let _ = ctx.run(Default::default(), |ctx| {
            let p = ctx.layer_painter(LayerId::new(Order::Tooltip, Id::new("scratch_test")));
            for kind in AnimKind::all() {
                for step in 0..25 { scenes::draw_scene(&p, Pos2::ZERO, &pal, kind, step as f32 / 25.0, &mut buf); }
            }
        });
        assert!(buf.capacity() == cap0 && buf.capacity() <= SCRATCH_CAP && buf.as_ptr() == ptr0);
    }

    #[test]
    fn placement_clamps_all_corners_960x600() {
        let (screen, size) = (Rect::from_min_size(Pos2::ZERO, vec2(960.0, 600.0)), vec2(300.0, 220.0));
        let inner = screen.shrink(4.0);
        for c in [pos2(0.0, 0.0), pos2(959.0, 0.0), pos2(0.0, 599.0), pos2(959.0, 599.0), pos2(480.0, 300.0)] {
            let r = auto_place_tooltip_rect(c, size, screen);
            assert!(inner.contains_rect(r) && !r.contains(c), "bad rect {r:?} for {c:?}");
        }
        assert_eq!(auto_place_tooltip_rect(pos2(959.0, 599.0), vec2(1200.0, 900.0), screen).min, pos2(4.0, 4.0));
    }

    #[test]
    fn stream_slot_evicts_to_zero() {
        let (ctx, mut slot, reads) = (Context::default(), StreamSlot::default(), Arc::new(AtomicUsize::new(0)));
        assert!(slot.is_empty());
        let _ = ctx.run(Default::default(), |ctx| {
            assert!(slot.open(ctx, Box::new(DummySource(Arc::clone(&reads)))).is_some() && !slot.is_empty());
            let (id0, sz0) = slot.frame(0.0).expect("frame 0");
            assert_eq!((sz0, reads.load(Ordering::Relaxed)), (vec2(16.0, 8.0), 1));
            assert_eq!(slot.frame(0.15).expect("frame 1").0, id0);
            assert_eq!(reads.load(Ordering::Relaxed), 2);
            let _ = slot.frame(0.16);
            assert_eq!(reads.load(Ordering::Relaxed), 2);
        });
        slot.close();
        assert!(slot.is_empty() && slot.frame(0.0).is_none());
    }

    #[test]
    fn wcag_contrast_all_six_themes() {
        assert!(EXPLAINER_CATALOG.len() >= 38);
        for theme_id in CockpitThemeId::ALL {
            let (pal, name) = (ExplainerPalette::from_theme(&theme_id.tokens()), theme_id.label());
            assert!(scenes::contrast_ratio(pal.text, pal.bg) >= 4.5, "{name} text/bg");
            assert!(scenes::contrast_ratio(pal.muted, pal.bg) >= 4.5, "{name} muted/bg");
            assert!(scenes::contrast_ratio(pal.badge_fg, pal.badge_native) >= 4.5, "{name} badge_native");
            assert!(scenes::contrast_ratio(pal.badge_fg, pal.badge_foam) >= 4.5, "{name} badge_foam");
            assert!(scenes::contrast_ratio(pal.badge_fg, pal.badge_export) >= 4.5, "{name} badge_export");
            for (lbl, c) in [("accent", pal.accent), ("accent_alt", pal.accent_alt), ("hot", pal.hot), ("cold", pal.cold), ("text", pal.text)] {
                assert!(scenes::contrast_ratio(c, pal.inset) >= 3.0, "{name} {lbl}/inset");
            }
        }
    }

    #[test]
    #[cfg_attr(debug_assertions, ignore)]
    fn procedural_frame_under_150us() {
        let (ctx, pal) = (Context::default(), ExplainerPalette::from_theme(&CockpitThemeId::ObsidianAlertT3.tokens()));
        let mut buf = Vec::with_capacity(SCRATCH_CAP);
        let _ = ctx.run(Default::default(), |ctx| {
            let p = ctx.layer_painter(LayerId::new(Order::Tooltip, Id::new("bench_test")));
            for kind in AnimKind::all() {
                for i in 0..100 { scenes::draw_scene(&p, Pos2::ZERO, &pal, kind, i as f32 / 100.0, &mut buf); }
                let start = Instant::now();
                for i in 0..1000 { scenes::draw_scene(&p, Pos2::ZERO, &pal, kind, (i % 100) as f32 / 100.0, &mut buf); }
                let avg = start.elapsed() / 1000;
                assert!(avg < Duration::from_micros(150), "{kind:?} avg {avg:?} >= 150us");
            }
        });
    }
}
