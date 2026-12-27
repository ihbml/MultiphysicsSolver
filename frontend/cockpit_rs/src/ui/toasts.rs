//! Non-blocking toast notifications, modal backdrop scrim, and active-job cancel pill.
//! All UI labels use strictly pure ASCII characters.

use std::time::{Duration, Instant};

use egui::{Align2, Color32, CornerRadius, Id, Order, Pos2, Rect, RichText, Stroke};

use crate::ui::theme::{current_tokens, ThemeTokens};

const MAX_TOASTS: usize = 4;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ToastKind {
    Info,
    Success,
    Warn,
    Error,
}

impl ToastKind {
    fn accent(self, t: &ThemeTokens) -> Color32 {
        match self {
            Self::Info => t.info_col,
            Self::Success => t.ok_col,
            Self::Warn => t.warn_col,
            Self::Error => t.err_col,
        }
    }

    fn default_duration_s(self) -> f32 {
        match self {
            Self::Info | Self::Success => 4.0_f32,
            Self::Warn => 5.5_f32,
            Self::Error => 7.0_f32,
        }
    }
}

#[derive(Clone, Debug)]
pub struct ToastEntry {
    pub message: String,
    pub kind: ToastKind,
    pub created_at: Instant,
    pub duration_s: f32,
}

/// Pushes a toast onto the stack, capping length at 4 by dropping the oldest entry.
pub fn push_toast(list: &mut Vec<ToastEntry>, kind: ToastKind, msg: impl Into<String>) {
    while list.len() >= MAX_TOASTS {
        list.remove(0);
    }
    list.push(ToastEntry {
        message: msg.into(),
        kind,
        created_at: Instant::now(),
        duration_s: kind.default_duration_s(),
    });
}

/// Drops expired toasts and returns `true` if any active toasts remain.
pub fn prune_expired_toasts(list: &mut Vec<ToastEntry>, now: Instant) -> bool {
    list.retain(|entry| now.saturating_duration_since(entry.created_at).as_secs_f32() < entry.duration_s);
    !list.is_empty()
}

/// Paints a matte dark backdrop scrim beneath foreground modals and blocks pointer pass-through.
pub fn draw_modal_scrim(ctx: &egui::Context, visible: bool) {
    if !visible {
        return;
    }
    let rect = ctx.screen_rect();
    egui::Area::new(Id::new("modal_scrim_area"))
        .order(Order::Middle)
        .fixed_pos(rect.min)
        .interactable(true)
        .show(ctx, |ui| {
            let (r, _) = ui.allocate_exact_size(rect.size(), egui::Sense::click_and_drag());
            ui.painter().rect_filled(
                r,
                CornerRadius::ZERO,
                Color32::from_rgba_unmultiplied(8, 9, 12, 132),
            );
        });
}

/// Renders active toasts top-center below the header (`y = 66.0`). Clicking any toast dismisses it.
pub fn draw_toast_stack(ctx: &egui::Context, toasts: &mut Vec<ToastEntry>) {
    let now = Instant::now();
    if !prune_expired_toasts(toasts, now) {
        return;
    }
    let t = current_tokens(ctx);
    let mut dismiss_idx: Option<usize> = None;

    egui::Area::new(Id::new("cfd_toast_stack"))
        .order(Order::Foreground)
        .anchor(Align2::CENTER_TOP, egui::vec2(0.0_f32, 66.0_f32))
        .show(ctx, |ui| {
            ui.vertical_centered(|ui| {
                ui.spacing_mut().item_spacing.y = 4.0_f32;
                for (i, entry) in toasts.iter().enumerate() {
                    let age = now.saturating_duration_since(entry.created_at).as_secs_f32();
                    let remain = (entry.duration_s - age).max(0.0_f32);
                    let fade = (remain / 0.45_f32).clamp(0.0_f32, 1.0_f32);
                    let alpha = (fade * 242.0_f32).round() as u8;
                    let accent = entry.kind.accent(&t).gamma_multiply(fade);
                    let fill = Color32::from_rgba_unmultiplied(t.elevated.r(), t.elevated.g(), t.elevated.b(), alpha);
                    let border = t.active_border.gamma_multiply(fade);
                    let text_col = t.text_primary.gamma_multiply(fade);

                    let frame = egui::Frame::new()
                        .fill(fill)
                        .stroke(Stroke::new(1.0_f32, border))
                        .corner_radius(CornerRadius::same(2))
                        .inner_margin(egui::Margin { left: 10, right: 10, top: 5, bottom: 5 });
                    let resp = frame.show(ui, |ui| {
                        ui.horizontal(|ui| {
                            ui.label(RichText::new(&entry.message).monospace().size(10.5_f32).color(text_col));
                            ui.label(RichText::new("x").monospace().size(9.5_f32).color(t.text_muted.gamma_multiply(fade)));
                        });
                    });
                    let r = resp.response.rect;
                    ui.painter().rect_filled(
                        Rect::from_min_max(r.min, Pos2::new(r.left() + 3.0_f32, r.bottom())),
                        CornerRadius::same(1),
                        accent,
                    );
                    if ui.interact(r, Id::new(("cfd_toast_item", i)), egui::Sense::click())
                        .on_hover_text("Click to dismiss")
                        .clicked()
                    {
                        dismiss_idx = Some(i);
                    }
                }
            });
        });

    if let Some(i) = dismiss_idx {
        if i < toasts.len() {
            toasts.remove(i);
        }
    }
    if !toasts.is_empty() {
        ctx.request_repaint_after(Duration::from_millis(120));
    }
}

/// Compact pill showing an active background job with an optional `Cancel` button.
/// Returns `true` if `Cancel` was clicked.
pub fn draw_active_job_pill(ui: &mut egui::Ui, label: &str, can_cancel: bool) -> bool {
    let t = current_tokens(ui.ctx());
    let mut cancel_clicked = false;
    egui::Frame::new()
        .fill(t.active_pill)
        .stroke(Stroke::new(1.0_f32, t.warn_col.gamma_multiply(0.65_f32)))
        .corner_radius(CornerRadius::same(2))
        .inner_margin(egui::Margin::symmetric(6, 1))
        .show(ui, |ui| {
            ui.horizontal(|ui| {
                ui.spacing_mut().item_spacing.x = 5.0_f32;
                let (dot_rect, _) = ui.allocate_exact_size(egui::vec2(6.0_f32, 6.0_f32), egui::Sense::hover());
                ui.painter().circle_filled(dot_rect.center(), 2.5_f32, t.warn_col);
                ui.label(RichText::new(label).monospace().size(9.5_f32).color(t.text_primary));
                if can_cancel
                    && ui
                        .add(
                            egui::Button::new(RichText::new("Cancel").size(9.0_f32).color(t.err_col))
                                .fill(t.elevated)
                                .stroke(Stroke::new(1.0_f32, t.err_col.gamma_multiply(0.6_f32)))
                                .corner_radius(CornerRadius::same(2)),
                        )
                        .on_hover_text("Cancel active backend job")
                        .clicked()
                {
                    cancel_clicked = true;
                }
            });
        });
    cancel_clicked
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn push_toast_caps_at_four_and_drops_oldest() {
        let mut list = Vec::new();
        for i in 0..6 {
            push_toast(&mut list, ToastKind::Info, format!("msg-{i}"));
        }
        assert_eq!(list.len(), 4);
        assert_eq!(list[0].message, "msg-2");
        assert_eq!(list[3].message, "msg-5");
    }

    #[test]
    fn prune_expired_toasts_drops_only_elapsed() {
        let start = Instant::now();
        let mut list = vec![
            ToastEntry { message: "short".into(), kind: ToastKind::Info, created_at: start, duration_s: 1.0 },
            ToastEntry { message: "long".into(), kind: ToastKind::Error, created_at: start, duration_s: 5.0 },
        ];
        assert!(prune_expired_toasts(&mut list, start + Duration::from_millis(2000)));
        assert_eq!(list.len(), 1);
        assert_eq!(list[0].message, "long");
        assert!(!prune_expired_toasts(&mut list, start + Duration::from_millis(6000)));
        assert!(list.is_empty());
    }
}
