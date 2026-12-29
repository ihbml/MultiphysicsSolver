use std::f32::consts::{PI, TAU};
use egui::{pos2, vec2, Align2, Color32, CornerRadius, FontId, Painter, Pos2, Rect, Stroke, StrokeKind, Vec2};
use crate::ui::theme::ThemeTokens;

/// Every scene draws in this local coordinate box (specimen left, curve/vector right).
pub const SCENE_SIZE: Vec2 = Vec2::new(280.0, 88.0);
/// Caller-owned scratch buffer capacity; polylines never grow beyond this cap.
pub const SCRATCH_CAP: usize = 128;
const PLOT: Plot = Plot([167.0, 8.0, 270.0, 72.0]);
const SAMPLES: usize = 40;
type Xy = (f32, f32);

/// WCAG-checked semantic palette derived from active `ThemeTokens`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ExplainerPalette {
    pub bg: Color32, pub inset: Color32, pub border: Color32, pub text: Color32, pub muted: Color32,
    pub accent: Color32, pub accent_alt: Color32, pub hot: Color32, pub cold: Color32, pub grid: Color32,
    pub badge_native: Color32, pub badge_foam: Color32, pub badge_export: Color32, pub badge_fg: Color32,
}

impl ExplainerPalette {
    /// Map theme tokens to high-contrast colors without using low-contrast primary CTA blue.
    pub fn from_theme(t: &ThemeTokens) -> Self {
        let (bg, inset, border) = (t.elevated, t.canvas, t.active_border);
        let text_goal = if t.is_light { Color32::BLACK } else { Color32::WHITE };
        let text = ensure_contrast(ensure_contrast(t.text_primary, bg, 4.5, text_goal), inset, 3.0, text_goal);
        let muted = ensure_contrast(t.text_muted, bg, 4.5, text);
        let accent = ensure_contrast(t.ok_col, inset, 3.0, text);
        let accent_alt = ensure_contrast(t.warn_col, inset, 3.0, text);
        let hot = ensure_contrast(t.err_col, inset, 3.0, text);
        let cold = ensure_contrast(t.info_col, inset, 3.0, text);
        let grid = lerp_rgb(t.hairline, t.active_border, 0.5);
        let badge_fg = if t.is_light { Color32::WHITE } else { Color32::from_rgb(0x0D, 0x0E, 0x12) };
        let badge_goal = if t.is_light { Color32::BLACK } else { Color32::WHITE };
        Self {
            bg, inset, border, text, muted, accent, accent_alt, hot, cold, grid,
            badge_native: ensure_contrast(t.ok_col, badge_fg, 4.5, badge_goal),
            badge_foam: ensure_contrast(t.info_col, badge_fg, 4.5, badge_goal),
            badge_export: ensure_contrast(t.warn_col, badge_fg, 4.5, badge_goal),
            badge_fg,
        }
    }
}

pub(crate) fn relative_luminance(c: Color32) -> f64 {
    let lin = |ch: u8| {
        let s = f64::from(ch) / 255.0;
        if s <= 0.03928 { s / 12.92 } else { ((s + 0.055) / 1.055).powf(2.4) }
    };
    0.2126 * lin(c.r()) + 0.7152 * lin(c.g()) + 0.0722 * lin(c.b())
}

pub(crate) fn contrast_ratio(a: Color32, b: Color32) -> f64 {
    let (l1, l2) = (relative_luminance(a), relative_luminance(b));
    (l1.max(l2) + 0.05) / (l1.min(l2) + 0.05)
}

fn lerp_rgb(a: Color32, b: Color32, t: f32) -> Color32 {
    let u = t.clamp(0.0, 1.0);
    let ch = |x: u8, y: u8| (f32::from(x) + (f32::from(y) - f32::from(x)) * u).round() as u8;
    Color32::from_rgb(ch(a.r(), b.r()), ch(a.g(), b.g()), ch(a.b(), b.b()))
}

fn ensure_contrast(fg: Color32, bg: Color32, min_ratio: f64, toward: Color32) -> Color32 {
    if contrast_ratio(fg, bg) >= min_ratio { return fg; }
    (1..=16).map(|s| lerp_rgb(fg, toward, s as f32 / 16.0)).find(|&c| contrast_ratio(c, bg) >= min_ratio).unwrap_or(toward)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum AnimKind {
    HyperelasticStretch, ViscoelasticProny, PlasticityHysteresis, ShearThinningRheo,
    RealGasPengRobinson, PoroacousticJca, ThermalRunawayLightOff, AnisotropicRve,
    MagneticBH, PhaseChangeMushy,
}
use AnimKind::*;

type SceneEntry = (AnimKind, fn(&mut Pen<'_>, f32), [&'static str; 3]);
const SCENES: [SceneEntry; 10] = [
    (HyperelasticStretch, hyperelastic, ["specimen at constant volume", "sigma", "stretch lambda"]),
    (ViscoelasticProny, prony_sls, ["G_inf || Maxwell dashpot", "G(t)", "time"]),
    (PlasticityHysteresis, hysteresis, ["slip bands while yielding", "sigma", "strain eps"]),
    (ShearThinningRheo, rheology, ["duct profile u(y) + tracers", "eta", "log shear rate"]),
    (RealGasPengRobinson, real_gas, ["compressed at T = 0.9 Tc", "p", "log v"]),
    (PoroacousticJca, poroacoustic, ["air, porous layer, rigid wall", "alpha", "log f"]),
    (ThermalRunawayLightOff, runaway, ["SEI -> sep -> cathode -> vent", "T", "time"]),
    (AnisotropicRve, anisotropic_rve, ["q = -K grad T bends to fibers", "q", "fiber angle theta"]),
    (MagneticBH, magnetic, ["domains align with H", "B", "H"]),
    (PhaseChangeMushy, melting, ["melt, mushy zone, solid", "f_liq", "T"]),
];

pub const LABEL_ANCHORS: [(f32, f32, Align2); 3] = [
    (8.0, 86.0, Align2::LEFT_BOTTOM), (161.0, 5.0, Align2::RIGHT_TOP), (272.0, 86.0, Align2::RIGHT_BOTTOM),
];
impl AnimKind {
    pub const ALL: [Self; 10] = [
        HyperelasticStretch, ViscoelasticProny, PlasticityHysteresis, ShearThinningRheo, RealGasPengRobinson,
        PoroacousticJca, ThermalRunawayLightOff, AnisotropicRve, MagneticBH, PhaseChangeMushy,
    ];
    pub fn all() -> impl Iterator<Item = Self> { Self::ALL.into_iter() }
    pub const fn labels(self) -> [&'static str; 3] { SCENES[self as usize].2 }
}

/// Draw one animation frame (`phase` in `0..1`) at top-left `o` with zero growth past `SCRATCH_CAP`.
pub fn draw_scene(p: &Painter, o: Pos2, pal: &ExplainerPalette, kind: AnimKind, phase: f32, buf: &mut Vec<Pos2>) {
    buf.clear();
    if buf.capacity() < SCRATCH_CAP { buf.reserve_exact(SCRATCH_CAP - buf.capacity()); }
    SCENES[kind as usize].1(&mut Pen { p, o, pal, buf }, phase);
}

/// Draw pure-ASCII caption and axis labels for `kind`.
pub fn draw_labels(p: &Painter, o: Pos2, pal: &ExplainerPalette, kind: AnimKind) {
    for (label, (x, y, align)) in kind.labels().into_iter().zip(LABEL_ANCHORS) {
        p.text(o + vec2(x, y), align, label, FontId::proportional(9.5), pal.muted);
    }
}

#[derive(Clone, Copy)]
struct Plot([f32; 4]);
impl Plot {
    fn at(self, (u, v): Xy) -> Xy {
        let [x0, y0, x1, y1] = self.0;
        (x0 + (x1 - x0) * u, y1 + (y0 - y1) * v.clamp(0.0, 1.0))
    }
}

struct Pen<'a> { p: &'a Painter, o: Pos2, pal: &'a ExplainerPalette, buf: &'a mut Vec<Pos2> }
impl Pen<'_> {
    fn pos(&self, (x, y): Xy) -> Pos2 { self.o + vec2(x, y) }
    fn seg(&self, a: Xy, b: Xy, w: f32, c: Color32) { self.p.line_segment([self.pos(a), self.pos(b)], (w, c)); }
    fn dot(&self, at: Xy, r: f32, c: Color32) { self.p.circle_filled(self.pos(at), r, c); }
    fn rect(&self, [x0, y0, x1, y1]: [f32; 4], c: Color32) {
        self.p.rect_filled(Rect::from_min_max(self.pos((x0, y0)), self.pos((x1, y1))), 0.0, c);
    }
    fn bars(&self, bars: [[f32; 4]; 2]) { bars.into_iter().for_each(|b| self.rect(b, self.pal.muted)); }
    fn guide(&self, a: Xy, b: Xy, c: Color32) { self.seg(PLOT.at(a), PLOT.at(b), 1.0, c); }
    fn tint(&self, c: Color32, amount: f32) -> Color32 { self.pal.inset.lerp_to_gamma(c, amount) }
    fn dash(&self, a: Xy, b: Xy, w: f32, c: Color32) {
        let (dx, dy) = (b.0 - a.0, b.1 - a.1);
        let n = (dx.hypot(dy) / 3.5).floor() as usize;
        for i in (0..n).step_by(2) {
            let (t0, t1) = (i as f32 / n.max(1) as f32, (i + 1).min(n) as f32 / n.max(1) as f32);
            self.seg((a.0 + dx * t0, a.1 + dy * t0), (a.0 + dx * t1, a.1 + dy * t1), w, c);
        }
    }
    fn marker(&self, uv: Xy) {
        self.dot(PLOT.at(uv), 5.0, self.pal.inset);
        self.dot(PLOT.at(uv), 3.3, self.pal.hot);
    }
    fn arrow(&self, (x, y): Xy, (dx, dy): Xy, w: f32, c: Color32) {
        let len = dx.hypot(dy);
        if len < 1.5 { return; }
        let (tip, h) = ((x + dx, y + dy), len.min(4.8) / len);
        let barb = |s: f32| (tip.0 - h * (dx - s * dy), tip.1 - h * (dy + s * dx));
        for a in [(x, y), barb(0.6), barb(-0.6)] { self.seg(a, tip, w, c); }
    }
    fn poly(&mut self, plot: Plot, points: impl Iterator<Item = Xy>, w: f32, c: Color32) {
        self.buf.clear();
        let (cap, o) = (self.buf.capacity(), self.o);
        for (x, y) in points.take(cap).map(|uv| plot.at(uv)) { self.buf.push(pos2(o.x + x, o.y + y)); }
        for s in self.buf.windows(2) { self.p.line_segment([s[0], s[1]], (w, c)); }
    }
    fn curve(&mut self, plot: Plot, (a, b): Xy, w: f32, c: Color32, f: impl Fn(f32) -> f32) {
        let n = SAMPLES.min(self.buf.capacity().saturating_sub(1));
        self.poly(plot, (0..=n).map(|i| a + (b - a) * i as f32 / n as f32).map(|u| (u, f(u))), w, c);
    }
    fn spring(&mut self, x0: f32, x1: f32, y: f32, c: Color32) {
        let zz = (0..=16).map(|i| (i as f32 / 16.0, if (1..=15).contains(&i) { [0.5, 1.0, 0.5, 0.0][i % 4] } else { 0.5 }));
        self.poly(Plot([x0, y - 5.0, x1, y + 5.0]), zz, 1.5, c);
    }
    fn trace(&mut self, a: f32, u: f32, f: impl Fn(f32) -> f32) {
        self.guide((0.0, 0.0), (0.0, 1.0), self.pal.grid);
        self.guide((0.0, 0.0), (1.0, 0.0), self.pal.grid);
        self.curve(PLOT, (a, 1.0), 1.1, self.pal.muted, &f);
        self.curve(PLOT, (a, u.max(a)), 2.2, self.pal.accent, &f);
        self.marker((u, if u < a { 0.0 } else { f(u) }));
    }
}

fn wave(phase: f32) -> f32 { 0.5 - 0.5 * (TAU * phase).cos() }
fn ease(x: f32) -> f32 { let x = x.clamp(0.0, 1.0); x * x * (3.0 - 2.0 * x) }
fn sig(x: f32) -> f32 { 1.0 / (1.0 + (-x).exp()) }
fn hash(i: u32) -> f32 { (i.wrapping_mul(2_654_435_761) >> 16) as f32 / 65_536.0 }

fn hyperelastic(d: &mut Pen<'_>, phase: f32) {
    let (pal, s, lam) = (d.pal, wave(phase), 1.0 + 2.3 * wave(phase));
    let (x1, h) = (14.0 + 34.0 * lam, 23.0 / lam.sqrt());
    d.rect([14.0, 38.0 - h, x1, 38.0 + h], d.tint(pal.accent, 0.30));
    for i in 0..=6 {
        let (x, y) = (14.0 + (x1 - 14.0) * i as f32 / 6.0, 38.0 - h + h * (i / 2) as f32 / 1.5);
        d.seg((x, 38.0 - h), (x, 38.0 + h), 1.0, pal.accent);
        d.seg((14.0, y), (x1, y), 1.0, pal.accent);
    }
    d.bars([[9.0, 12.0, 14.0, 64.0], [x1, 12.0, x1 + 5.0, 64.0]]);
    d.arrow((x1 + 7.0, 38.0), (4.0 + 12.0 * s, 0.0), 1.6, pal.hot);
    d.trace(0.0, s, |u| { let l = 1.0 + 2.3 * u; let i = l * l + 2.0 / l - 3.0; 2.0 * (l - 1.0 / (l * l)) * (0.5 - 0.06 * i + 0.006 * i * i) / 2.6 });
}

/// SLS parallel equilibrium spring (G_inf) + Maxwell spring-dashpot arm with constant-length rod.
fn prony_sls(d: &mut Pen<'_>, phase: f32) {
    let (pal, step) = (d.pal, 0.12);
    let relax = |u: f32| 0.50 * (-u / 0.07).exp() + 0.28 * (-u / 0.30).exp();
    let applied = ease((phase - step) / 0.04);
    let (xr, g_now) = (92.0 + 30.0 * applied, if phase < step { 0.0 } else { relax(phase - step) });
    let xs = 48.0 + 30.0 * applied * (g_now / 0.78).clamp(0.0, 1.0);
    let (y_top, y_bot, piston) = (24.0, 52.0, xs + 36.0);
    d.bars([[9.0, 12.0, 13.0, 64.0], [xr, 12.0, xr + 4.0, 64.0]]);
    d.spring(13.0, xr, y_top, pal.accent_alt);
    d.spring(13.0, xs, y_bot, pal.accent);
    d.rect([xr - 42.0, y_bot - 7.5, xr, y_bot + 7.5], d.tint(pal.cold, 0.25));
    d.seg((xr - 42.0, y_bot - 7.5), (xr, y_bot - 7.5), 1.3, pal.text);
    d.seg((xr - 42.0, y_bot + 7.5), (xr, y_bot + 7.5), 1.3, pal.text);
    d.seg((xs, y_bot), (piston, y_bot), 1.5, pal.text);
    d.seg((piston, y_bot - 5.5), (piston, y_bot + 5.5), 2.4, pal.cold);
    d.dash(PLOT.at((0.0, 0.18)), PLOT.at((1.0, 0.18)), 1.0, pal.muted);
    d.trace(step, phase, |u| 0.18 + relax((u - step).max(0.0)));
}

fn cycle(d: &mut Pen<'_>, phase: f32, up: impl Fn(f32) -> f32) -> Xy {
    let (pal, rising) = (d.pal, phase < 0.5);
    let u = if rising { 2.0 * phase } else { 2.0 - 2.0 * phase };
    let at = |x: f32, r: bool| 0.5 + 0.46 * if r { up(2.0 * x - 1.0) } else { -up(1.0 - 2.0 * x) };
    for i in 1..16 { let s = i as f32 / 16.0; d.guide((s, at(s, true)), (s, at(s, false)), d.tint(pal.accent, 0.28)); }
    d.guide((0.0, 0.5), (1.0, 0.5), pal.grid);
    d.guide((0.5, 0.0), (0.5, 1.0), pal.grid);
    for side in [true, false] { d.curve(PLOT, (0.0, 1.0), 1.1, pal.muted, |x| at(x, side)); }
    d.curve(PLOT, (if rising { 0.0 } else { 1.0 }, u), 2.2, pal.accent, |x| at(x, rising));
    d.marker((u, at(u, rising)));
    (2.0 * u - 1.0, (at(u, rising) - 0.5) / 0.46)
}

fn hysteresis(d: &mut Pen<'_>, phase: f32) {
    let up = |x: f32| 2.0 * (1.0 - (-2.6 * (x + 1.0)).exp()) / (1.0 - (-5.2f32).exp()) - 1.0;
    let ((strain, stress), pal) = (cycle(d, phase, up), d.pal);
    let (x0, x1, h) = (22.0, 100.0 + 16.0 * strain, 14.0 - 2.0 * strain);
    let yielding = (((2.0 * phase).fract() - 0.12) / 0.2).clamp(0.0, 1.0);
    d.rect([x0, 38.0 - h, x1, 38.0 + h], d.tint(pal.accent, 0.30));
    for i in 0..6 {
        let x = x0 + (x1 - x0) * (0.1 + 0.13 * i as f32);
        d.seg((x, 38.0 + h), (x + h, 38.0 - h), 1.6, d.tint(pal.accent, 0.30).lerp_to_gamma(pal.hot, yielding));
    }
    d.bars([[x0 - 6.0, 16.0, x0, 60.0], [x1, 16.0, x1 + 6.0, 60.0]]);
    d.arrow((x1 + 9.0 + 20.0 * (-stress).max(0.0), 38.0), (20.0 * stress, 0.0), 1.6, pal.hot);
}

/// Carreau fluid duct flow with velocity profile morphing and animated Lagrangian tracers.
fn rheology(d: &mut Pen<'_>, phase: f32) {
    let (pal, s) = (d.pal, wave(phase));
    let shear2 = |u: f32| 10f32.powf(2.0 * (4.5 * u - 1.5));
    let n = 1.0 - 0.75 * shear2(s) / (1.0 + shear2(s));
    let e = (n + 1.0) / n;
    let speed = |v: f32| 0.68 * (1.0 - (2.0 * v - 1.0).abs().powf(e)) * (e + 1.0) / e;
    let duct = Plot([14.0, 12.0, 144.0, 66.0]);
    d.bars([[10.0, 8.0, 148.0, 12.0], [10.0, 66.0, 148.0, 70.0]]);
    d.poly(duct, (0..=36).map(|i| i as f32 / 36.0).map(|v| (speed(v), v)), 2.0, pal.accent_alt);
    for i in 0..5 {
        let v = 0.1 + 0.2 * i as f32;
        let prof = speed(v);
        d.arrow((14.0, duct.at((prof, v)).1), ((duct.at((prof, v)).0 - 16.0).max(2.0), 0.0), 1.1, pal.muted);
        d.dot(duct.at(((phase * 1.4 * prof + hash(i)).fract(), v)), 1.9, pal.accent);
    }
    d.trace(0.0, s, |u| 0.94 - 0.84 * (1.0 + shear2(u)).log10() / 6.0);
}

const SATURATION: [[f32; 4]; 5] = [
    [0.85, 0.3184, 0.4126, 6.6801], [0.90, 0.4848, 0.4630, 4.1168], [0.96, 0.7606, 0.5824, 2.1953],
    [0.98, 0.8742, 0.6683, 1.6889], [0.997, 0.9803, 0.8446, 1.2054],
];

fn peng_robinson(tr: f32, vr: f32) -> f32 {
    let (x, b) = (0.307401 * vr, 0.077796);
    let alpha = (1.0 + 0.6723 * (1.0 - tr.sqrt())).powi(2);
    tr / (x - b) - 0.457236 * alpha / (x * x + 2.0 * b * x - b * b)
}

fn real_gas(d: &mut Pen<'_>, phase: f32) {
    let (pal, lo, span, [tr, p_sat, v_liq, v_gas]) = (d.pal, 0.4f32, 22.5f32, SATURATION[1]);
    let volume = |u: f32| lo * span.powf(u);
    let uv = |v: f32, p: f32| ((v / lo).log(span), p / 1.7);
    for hotter in [1.0, 1.15] { d.curve(PLOT, (0.0, 1.0), 1.0, d.tint(pal.muted, 0.6), |u| peng_robinson(hotter, volume(u)) / 1.7); }
    let dome = SATURATION.iter().map(|s| uv(s[2], s[1])).chain([uv(1.0, 1.0)]).chain(SATURATION.iter().rev().map(|s| uv(s[3], s[1])));
    d.poly(PLOT, dome, 1.5, pal.cold);
    d.dot(PLOT.at(uv(1.0, 1.0)), 2.5, pal.text);
    let u = 0.97 - 0.94 * wave(phase);
    d.trace(0.0, u, |x| { let v = volume(x); (if (v_liq..v_gas).contains(&v) { p_sat } else { peng_robinson(tr, v) }) / 1.7 });
    let (v, x1) = (volume(u), 34.0 + 100.0 * u);
    let level = 66.0 - 54.0 * ((v_gas - v) / (v_gas - v_liq)).clamp(0.0, 1.0) * v_liq / v.max(v_liq);
    d.rect([12.0, 12.0, x1, 66.0], d.tint(pal.accent, 0.12));
    d.rect([12.0, level, x1, 66.0], d.tint(pal.cold, 0.55));
    for i in 0..14 {
        let (a, fast) = (i as f32, (2 + i % 4) as f32);
        let (x, y) = (wave(phase * (fast + 1.0) + a * 0.37), 15.0 + 48.0 * wave(phase * fast + a * 0.61));
        if y < level - 2.0 { d.dot((15.0 + (x1 - 18.0) * x, y), 1.6, pal.accent); }
    }
    d.bars([[9.0, 9.0, 146.0, 12.0], [9.0, 66.0, 146.0, 69.0]]);
    d.bars([[9.0, 9.0, 12.0, 69.0], [x1, 12.0, x1 + 5.0, 66.0]]);
}

const ABSORPTION: [f32; 17] = [
    0.049, 0.079, 0.124, 0.189, 0.276, 0.384, 0.508, 0.639, 0.769, 0.887, 0.971, 0.996,
    0.957, 0.905, 0.944, 0.996, 0.954,
];

fn poroacoustic(d: &mut Pen<'_>, phase: f32) {
    let (pal, s) = (d.pal, wave(phase));
    let alpha = |u: f32| { let (i, f) = ((u * 16.0) as usize, (u * 16.0).fract()); 0.95 * (ABSORPTION[i.min(16)] * (1.0 - f) + ABSORPTION[(i + 1).min(16)] * f) };
    d.rect([82.0, 9.0, 140.0, 67.0], d.tint(pal.muted, 0.18));
    for i in 0..40 { let (col, row) = ((i / 5) as f32, (i % 5) as f32); d.dot((86.0 + 7.0 * col, 15.0 + 11.0 * row + 4.0 * (col % 2.0)), 1.7, d.tint(pal.muted, 0.65)); }
    d.rect([140.0, 7.0, 146.0, 69.0], pal.muted);
    let (waves, loss) = (1.5 + 3.5 * s, 0.4 + 3.6 * alpha(s));
    let field = |u: f32| 0.5 + 0.36 * (-loss * ((u - 0.56) / 0.44).max(0.0)).exp() * (TAU * (waves * u - 10.0 * phase)).sin();
    d.curve(Plot([8.0, 10.0, 82.0, 66.0]), (0.0, 1.0), 2.0, pal.accent, |u| field(0.56 * u));
    d.curve(Plot([82.0, 10.0, 140.0, 66.0]), (0.0, 1.0), 2.0, pal.hot, |u| field(0.56 + 0.44 * u));
    d.trace(0.0, s, alpha);
}

const RUNAWAY_STAGES: [(f32, f32); 4] = [(0.20, 0.08), (0.40, 0.10), (0.58, 0.13), (0.76, 0.60)];

/// 4-stage thermal runaway: SEI, separator, cathode, electrolyte light-off + venting sparks.
fn runaway(d: &mut Pen<'_>, phase: f32) {
    let (pal, u) = (d.pal, (phase * 1.2).min(1.0));
    let temp = |x: f32| (0.06 * x + RUNAWAY_STAGES.iter().map(|&(x0, h)| h * sig((x - x0) * 36.0)).sum::<f32>()).clamp(0.0, 0.98);
    let t_now = temp(u);
    for (i, &(onset, _)) in RUNAWAY_STAGES.iter().enumerate() {
        let (x0, burn) = (14.0 + 31.0 * i as f32, ((u - onset) / 0.12).clamp(0.0, 1.0));
        d.rect([x0, 26.0, x0 + 27.0, 64.0], d.tint(pal.cold, 0.32).lerp_to_gamma(pal.hot, burn));
    }
    let body = Rect::from_min_max(d.pos((12.0, 24.0)), d.pos((138.0, 66.0)));
    d.p.rect_stroke(body, CornerRadius::same(2), Stroke::new(1.2_f32, pal.text), StrokeKind::Inside);
    d.rect([64.0, 19.0, 86.0, 24.0], lerp_rgb(pal.muted, pal.hot, (t_now - 0.5).max(0.0) * 2.0));
    if u > 0.78 {
        for i in 0..7 {
            let (a, f) = (-PI * 0.5 + (i as f32 - 3.0) * 0.32, (phase * 6.0 + hash(i)).fract());
            let (dx, dy) = (a.cos(), a.sin());
            d.seg((75.0 + dx * (3.0 + 10.0 * f), 18.0 + dy * (3.0 + 10.0 * f)), (75.0 + dx * (6.0 + 10.0 * f), 18.0 + dy * (6.0 + 10.0 * f)), 1.5, pal.hot);
        }
    }
    d.dash(PLOT.at((0.0, 0.5)), PLOT.at((1.0, 0.5)), 1.0, pal.muted);
    d.trace(0.0, u, temp);
    for &(sx, _) in &RUNAWAY_STAGES { d.dot(PLOT.at((sx, temp(sx))), 2.6, if u >= sx { pal.hot } else { pal.muted }); }
}

/// Angled fibers with q = -K grad T flux vectors deviating from -grad T.
fn anisotropic_rve(d: &mut Pen<'_>, phase: f32) {
    let (pal, th, (k1, k2)) = (d.pal, 0.58 + 0.42 * (TAU * phase).sin(), (1.0, 0.14));
    let (sn, cs) = th.sin_cos();
    let sq = Rect::from_min_max(d.pos((24.0, 9.0)), d.pos((86.0, 71.0)));
    let (fib, nrm, clip) = (vec2(cs, -sn), vec2(sn, cs), d.p.with_clip_rect(sq));
    clip.rect_filled(sq, 0.0, d.tint(pal.accent_alt, 0.12));
    for i in -6..=6 {
        let c = sq.center() + nrm * (i as f32 * 7.5);
        clip.line_segment([c - fib * 60.0, c + fib * 60.0], (2.0, d.tint(pal.accent_alt, 0.65)));
    }
    d.seg((23.0, 9.0), (23.0, 71.0), 2.8, pal.hot);
    d.seg((87.0, 9.0), (87.0, 71.0), 2.8, pal.cold);
    let q = (k1 * cs * cs + k2 * sn * sn, -(k1 - k2) * sn * cs);
    for i in 0..9 {
        let (cx, cy) = (36.0 + 19.0 * (i % 3) as f32, 21.0 + 19.0 * (i / 3) as f32);
        d.arrow((cx - q.0 * 7.0, cy - q.1 * 7.0), (q.0 * 14.0, q.1 * 14.0), 1.4, pal.accent);
    }
    let (ox, oy, rad) = (212.0, 40.0, 32.0);
    d.dash((ox - cs * rad, oy + sn * rad), (ox + cs * rad, oy - sn * rad), 1.2, pal.accent_alt);
    d.arrow((ox, oy), (rad, 0.0), 1.6, pal.text);
    d.arrow((ox, oy), (q.0 * rad, q.1 * rad), 2.3, pal.accent);
    d.dot((ox, oy), 2.4, pal.hot);
}

fn magnetic(d: &mut Pen<'_>, phase: f32) {
    let up = |h: f32| (3.0 * (h - 0.3 * (1.0 - h * h))).tanh() / 3f32.tanh();
    let ((h, b), pal) = (cycle(d, phase, up), d.pal);
    for i in 0..12 {
        let (x, y) = (10.0 + 27.0 * (i % 4) as f32, 8.0 + 20.0 * (i / 4) as f32);
        let (sin, cos) = (2.4 * i as f32 + 0.7).sin_cos();
        let (mx, my) = (b + (1.0 - b.abs()) * cos, (1.0 - b.abs()) * sin);
        let r = 8.0 / mx.hypot(my).max(0.05);
        d.rect([x, y, x + 25.5, y + 18.5], d.tint(if mx > 0.0 { pal.accent } else { pal.cold }, 0.30));
        d.arrow((x + 12.7 - r * mx, y + 9.2 - r * my), (2.0 * r * mx, 2.0 * r * my), 1.4, pal.text);
    }
    d.arrow((135.0 - 14.0 * h, 38.0), (28.0 * h, 0.0), 1.6, pal.hot);
}

fn melting(d: &mut Pen<'_>, phase: f32) {
    let (pal, s) = (d.pal, (phase * 1.15).min(1.0).sqrt());
    let (liquidus, solidus) = (0.62 * s, 0.90 * s);
    let temperature = |u: f32| match u {
        _ if u < liquidus => 1.0 - 0.35 * u / liquidus,
        _ if u < solidus => 0.65 - 0.30 * (u - liquidus) / (solidus - liquidus),
        _ => 0.12 + 0.23 * (-(u - solidus) / 0.25).exp(),
    };
    let slab = Plot([14.0, 10.0, 148.0, 68.0]);
    let (x, melt, solid) = (|u: f32| slab.at((u, 0.0)).0, d.tint(pal.hot, 0.42), d.tint(pal.cold, 0.42));
    d.rect([8.0, 8.0, 14.0, 70.0], pal.hot);
    d.rect([x(0.0), 10.0, x(solidus), 68.0], melt);
    d.rect([x(solidus), 10.0, x(1.0), 68.0], solid);
    for i in 0..8 {
        let (reach, y) = ((0.55 + 0.45 * wave(0.29 * i as f32)) * (x(solidus) - x(liquidus)), 13.6 + 7.25 * i as f32);
        for (len, half) in [(1.0, 0.8), (0.7, 1.6), (0.4, 2.6)] { d.rect([x(solidus) - reach * len, y - half, x(solidus), y + half], solid); }
    }
    d.curve(slab, (0.0, 1.0), 1.8, pal.text, temperature);
    let probe = temperature(0.4);
    d.seg(slab.at((0.4, 0.0)), slab.at((0.4, 1.0)), 1.0, pal.text);
    d.dot(slab.at((0.4, probe)), 3.5, pal.text);
    d.guide((0.35, 0.0), (0.35, 1.0), d.tint(pal.muted, 0.6));
    d.guide((0.65, 0.0), (0.65, 1.0), d.tint(pal.muted, 0.6));
    d.trace(0.0, probe, |temp| { let f = ((temp - 0.35) / 0.30).clamp(0.0, 1.0); 0.95 * f * f * (3.0 - 2.0 * f) });
}
