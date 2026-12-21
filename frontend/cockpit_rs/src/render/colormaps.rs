//! 1-D perceptual Oklab colormaps baked into 256×1 RGBA8 lookup tables.
//!
//! Follows `frontend/design_reference/DESIGN_REFERENCE.md` §3 and §5:
//! - Control stops are interpolated in Ottosson's Oklab space for smooth lightness/chroma.
//! - Discrete banding quantizes the LUT at Ansys-style band centers
//!   `(floor(t * bands) + 0.5) / bands` so 3D viewport pixels and 2D legends match bit-for-bit.
//! - All LUT texels are strictly opaque (`alpha = 255`) per §5.6.
//! - `pick_signal_color` maximizes minimum Oklab `ΔE` across all 256 LUT texels between
//!   Vibrant Pink (`#FC75B4`) and Acid Lime (`#B9F500`) for `NaN`/`Inf` defect highlighting.

use serde::{Deserialize, Serialize};

const LUT_TEXELS: usize = 256;
const MAX_STOPS: usize = 16;

const VIBRANT_PINK: [u8; 3] = [0xFC, 0x75, 0xB4];
const VIBRANT_PINK_LABEL: &str = "Vibrant Pink";
const ACID_LIME: [u8; 3] = [0xB9, 0xF5, 0x00];
const ACID_LIME_LABEL: &str = "Acid Lime";

// ── Control stops (sRGB 8-bit) ───────────────────────────────────────────────

const INFERNO_STOPS: &[[u8; 3]] = &[
    [0x00, 0x00, 0x04], [0x1B, 0x0C, 0x41], [0x4A, 0x0C, 0x6B], [0x78, 0x1C, 0x6D],
    [0xA5, 0x2C, 0x60], [0xCF, 0x44, 0x46], [0xED, 0x69, 0x25], [0xFB, 0x9B, 0x06],
    [0xF7, 0xD1, 0x3D], [0xFC, 0xFF, 0xA4],
];

// Explicit Amber Gold (#FEC40B) midpoint prevents Emerald→Crimson gray mud.
const AMPEL_STOPS: &[[u8; 3]] = &[
    [0x00, 0x9E, 0x73], [0x5C, 0xC9, 0x5B], [0xFE, 0xC4, 0x0B],
    [0xF2, 0x6C, 0x22], [0xEF, 0x23, 0x3C],
];

// Confirmed sequential aerodynamics scale (DESIGN_REFERENCE.md §5.8).
const AERO_STOPS: &[[u8; 3]] = &[
    [0x05, 0x0B, 0x2E], [0x00, 0x4A, 0xFD], [0xDF, 0xE5, 0xEB],
];

const GREEN_WHITE_STOPS: &[[u8; 3]] = &[
    [0x0B, 0x3D, 0x24], [0x1E, 0x7F, 0x4E], [0x52, 0xB7, 0x88],
    [0xB7, 0xE4, 0xC7], [0xFF, 0xFF, 0xFF],
];

const DARK_EMBER_STOPS: &[[u8; 3]] = &[
    [0x03, 0x07, 0x1E], [0x37, 0x06, 0x17], [0x6A, 0x04, 0x0F], [0x9D, 0x02, 0x08],
    [0xD0, 0x00, 0x00], [0xDC, 0x2F, 0x02], [0xE8, 0x5D, 0x04], [0xF4, 0x8C, 0x06],
    [0xFA, 0xA3, 0x07], [0xFB, 0xB5, 0x39],
];

const FIRE_STOPS: &[[u8; 3]] = &[
    [0x80, 0x11, 0x00], [0xB6, 0x22, 0x03], [0xD7, 0x35, 0x02],
    [0xFC, 0x64, 0x00], [0xFF, 0x75, 0x00], [0xFA, 0xC0, 0x00],
];

// Neutral zero center at stop index 3 (#DDDCDC).
const MORELAND_COOL_WARM_STOPS: &[[u8; 3]] = &[
    [0x3B, 0x4C, 0xC0], [0x67, 0x88, 0xEE], [0x9A, 0xBB, 0xFF],
    [0xDD, 0xDC, 0xDC],
    [0xF7, 0xB8, 0x9C], [0xE3, 0x6B, 0x55], [0xB4, 0x04, 0x26],
];

const VIRIDIS_STOPS: &[[u8; 3]] = &[
    [0x44, 0x01, 0x54], [0x48, 0x28, 0x78], [0x3E, 0x4A, 0x89],
    [0x31, 0x68, 0x8E], [0x26, 0x82, 0x8E], [0x35, 0xB7, 0x79],
    [0x7A, 0xD1, 0x51], [0xBE, 0xE5, 0x4B], [0xFD, 0xE7, 0x25],
];

const CIVIDIS_STOPS: &[[u8; 3]] = &[
    [0x00, 0x22, 0x4E], [0x21, 0x3B, 0x6E], [0x4D, 0x56, 0x6C],
    [0x7A, 0x79, 0x77], [0xAB, 0xA0, 0x70], [0xDE, 0xC8, 0x51], [0xFE, 0xE8, 0x38],
];

const SCHLIEREN_STOPS: &[[u8; 3]] = &[
    [0x0B, 0x0D, 0x12], [0x3B, 0x42, 0x4E], [0x7E, 0x86, 0x94],
    [0xC5, 0xCC, 0xD6], [0xF7, 0xF9, 0xFC],
];

const TWILIGHT_STOPS: &[[u8; 3]] = &[
    [0xE2, 0xD9, 0xE2], [0x9E, 0x8D, 0xBB], [0x55, 0x55, 0xA1], [0x2F, 0x1D, 0x48],
    [0x5A, 0x1A, 0x3E], [0xA8, 0x49, 0x50], [0xD4, 0x95, 0x7E], [0xE2, 0xD9, 0xE2],
];

/// Built-in scientific CFD colormaps supported by the cockpit viewport and legends.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum ColormapId {
    Inferno,
    Ampel,
    Aero,
    GreenWhite,
    DarkEmber,
    Fire,
    MorelandCoolWarm,
    Viridis,
    Cividis,
    Schlieren,
    Twilight,
}

impl ColormapId {
    /// Complete ordered list of all built-in colormaps.
    pub const ALL: [Self; 11] = [
        Self::Inferno,
        Self::Ampel,
        Self::Aero,
        Self::GreenWhite,
        Self::DarkEmber,
        Self::Fire,
        Self::MorelandCoolWarm,
        Self::Viridis,
        Self::Cividis,
        Self::Schlieren,
        Self::Twilight,
    ];

    /// Human-readable display label for legend selectors and UI dropdowns.
    pub fn label(self) -> &'static str {
        match self {
            Self::Inferno => "Inferno",
            Self::Ampel => "Ampel",
            Self::Aero => "Aero",
            Self::GreenWhite => "Green-White",
            Self::DarkEmber => "Dark Ember",
            Self::Fire => "Fire",
            Self::MorelandCoolWarm => "Moreland Cool-Warm",
            Self::Viridis => "Viridis",
            Self::Cividis => "Cividis",
            Self::Schlieren => "Schlieren",
            Self::Twilight => "Twilight",
        }
    }

    /// Returns `true` for diverging colormaps centered around a neutral zero point.
    pub fn is_diverging(self) -> bool {
        matches!(self, Self::MorelandCoolWarm)
    }

    /// Returns `true` for colormaps with monotonically increasing perceptual lightness (`L*`).
    pub fn is_lstar_monotone(self) -> bool {
        matches!(
            self,
            Self::Inferno
                | Self::Viridis
                | Self::Cividis
                | Self::Aero
                | Self::GreenWhite
                | Self::DarkEmber
                | Self::Fire
                | Self::Schlieren
        )
    }

    fn stops(self) -> &'static [[u8; 3]] {
        match self {
            Self::Inferno => INFERNO_STOPS,
            Self::Ampel => AMPEL_STOPS,
            Self::Aero => AERO_STOPS,
            Self::GreenWhite => GREEN_WHITE_STOPS,
            Self::DarkEmber => DARK_EMBER_STOPS,
            Self::Fire => FIRE_STOPS,
            Self::MorelandCoolWarm => MORELAND_COOL_WARM_STOPS,
            Self::Viridis => VIRIDIS_STOPS,
            Self::Cividis => CIVIDIS_STOPS,
            Self::Schlieren => SCHLIEREN_STOPS,
            Self::Twilight => TWILIGHT_STOPS,
        }
    }
}

// ── sRGB ⇄ Oklab (Björn Ottosson) ────────────────────────────────────────────

fn srgb_to_linear(c: f32) -> f32 {
    let v = c.clamp(0.0_f32, 1.0_f32);
    if v <= 0.04045_f32 {
        v / 12.92_f32
    } else {
        ((v + 0.055_f32) / 1.055_f32).powf(2.4_f32)
    }
}

fn linear_to_srgb(c: f32) -> f32 {
    let v = c.clamp(0.0_f32, 1.0_f32);
    let s = if v <= 0.0031308_f32 {
        v * 12.92_f32
    } else {
        1.055_f32 * v.powf(1.0_f32 / 2.4_f32) - 0.055_f32
    };
    s.clamp(0.0_f32, 1.0_f32)
}

/// Converts normalized sRGB components (`[0, 1]`) to Ottosson's Oklab `[L, a, b]`.
pub fn srgb_to_oklab(r: f32, g: f32, b: f32) -> [f32; 3] {
    let rl = srgb_to_linear(r);
    let gl = srgb_to_linear(g);
    let bl = srgb_to_linear(b);

    let l = 0.4122214708_f32 * rl + 0.5363325363_f32 * gl + 0.0514459929_f32 * bl;
    let m = 0.2119034982_f32 * rl + 0.6806995451_f32 * gl + 0.1073969566_f32 * bl;
    let s = 0.0883024619_f32 * rl + 0.2817188376_f32 * gl + 0.6299787005_f32 * bl;

    let l_ = l.max(0.0_f32).cbrt();
    let m_ = m.max(0.0_f32).cbrt();
    let s_ = s.max(0.0_f32).cbrt();

    [
        0.2104542553_f32 * l_ + 0.7936177850_f32 * m_ - 0.0040720468_f32 * s_,
        1.9779984951_f32 * l_ - 2.4285922050_f32 * m_ + 0.4505937099_f32 * s_,
        0.0259040371_f32 * l_ + 0.7827717662_f32 * m_ - 0.8086757660_f32 * s_,
    ]
}

/// Converts Ottosson's Oklab `[L, a, b]` to clamped normalized sRGB (`[0, 1]`).
pub fn oklab_to_srgb(l: f32, a: f32, b: f32) -> [f32; 3] {
    let l_ = l + 0.3963377774_f32 * a + 0.2158037573_f32 * b;
    let m_ = l - 0.1055613458_f32 * a - 0.0638541728_f32 * b;
    let s_ = l - 0.0894841775_f32 * a - 1.2914855480_f32 * b;

    let l3 = l_ * l_ * l_;
    let m3 = m_ * m_ * m_;
    let s3 = s_ * s_ * s_;

    let rl = 4.0767416621_f32 * l3 - 3.3077115913_f32 * m3 + 0.2309699292_f32 * s3;
    let gl = -1.2684380046_f32 * l3 + 2.6097574011_f32 * m3 - 0.3413193965_f32 * s3;
    let bl = -0.0041960863_f32 * l3 - 0.7034186147_f32 * m3 + 1.7076147010_f32 * s3;

    [linear_to_srgb(rl), linear_to_srgb(gl), linear_to_srgb(bl)]
}

/// Computes perceptual Euclidean distance (`ΔE`) between two Oklab colors.
pub fn oklab_delta_e(a: [f32; 3], b: [f32; 3]) -> f32 {
    let dl = a[0] - b[0];
    let da = a[1] - b[1];
    let db = a[2] - b[2];
    (dl * dl + da * da + db * db).sqrt()
}

fn rgb_u8_to_oklab(rgb: [u8; 3]) -> [f32; 3] {
    srgb_to_oklab(
        f32::from(rgb[0]) / 255.0_f32,
        f32::from(rgb[1]) / 255.0_f32,
        f32::from(rgb[2]) / 255.0_f32,
    )
}

// ── LUT baking, exact sampling & collision-free signal selection ─────────────

fn sample_lab_stops(lab_stops: &[[f32; 3]], t: f32) -> [u8; 3] {
    let last = lab_stops.len() - 1;
    let scaled = t.clamp(0.0_f32, 1.0_f32) * (last as f32);
    let i0 = (scaled.floor() as usize).min(last.saturating_sub(1));
    let i1 = i0 + 1;
    let frac = (scaled - (i0 as f32)).clamp(0.0_f32, 1.0_f32);
    let a = lab_stops[i0];
    let b = lab_stops[i1];
    let rgb = oklab_to_srgb(
        a[0] + (b[0] - a[0]) * frac,
        a[1] + (b[1] - a[1]) * frac,
        a[2] + (b[2] - a[2]) * frac,
    );
    [
        (rgb[0] * 255.0_f32).round().clamp(0.0_f32, 255.0_f32) as u8,
        (rgb[1] * 255.0_f32).round().clamp(0.0_f32, 255.0_f32) as u8,
        (rgb[2] * 255.0_f32).round().clamp(0.0_f32, 255.0_f32) as u8,
    ]
}

/// Builds an opaque 256×1 RGBA8 lookup table interpolated smoothly in Oklab.
///
/// `discrete_bands <= 1` produces a continuous ramp; `discrete_bands > 1` quantizes
/// at exact Ansys-style band centers `(floor(t * bands) + 0.5) / bands`.
pub fn build_lut_rgba(id: ColormapId, discrete_bands: u32) -> [u8; 256 * 4] {
    let stops = id.stops();
    debug_assert!(stops.len() >= 2 && stops.len() <= MAX_STOPS);
    let mut lab_stops = [[0.0_f32; 3]; MAX_STOPS];
    for (dst, &rgb) in lab_stops.iter_mut().zip(stops.iter()) {
        *dst = rgb_u8_to_oklab(rgb);
    }
    let lab_slice = &lab_stops[..stops.len()];

    let mut lut = [0_u8; 256 * 4];
    for i in 0..LUT_TEXELS {
        let mut t = (i as f32) / 255.0_f32;
        if discrete_bands > 1 {
            let bands = discrete_bands as f32;
            let band_idx = (t * bands).floor().clamp(0.0_f32, bands - 1.0_f32);
            t = (band_idx + 0.5_f32) / bands;
        }
        let rgb = sample_lab_stops(lab_slice, t);
        let base = i * 4;
        lut[base] = rgb[0];
        lut[base + 1] = rgb[1];
        lut[base + 2] = rgb[2];
        lut[base + 3] = 255_u8;
    }
    lut
}

/// Builds an opaque 256×1 RGBA8 lookup table interpolated smoothly in Oklab,
/// optionally mirroring texel order (`i <-> 255 - i`) when `reversed` is `true`.
pub fn build_lut_rgba_ex(id: ColormapId, discrete_bands: u32, reversed: bool) -> [u8; 256 * 4] {
    let mut lut = build_lut_rgba(id, discrete_bands);
    if reversed {
        for i in 0..(LUT_TEXELS / 2) {
            let a = i * 4;
            let b = (LUT_TEXELS - 1 - i) * 4;
            for c in 0..4 {
                lut.swap(a + c, b + c);
            }
        }
    }
    lut
}

/// Samples the exact quantized byte triplet from `build_lut_rgba(id, discrete_bands)`
/// so 3D viewport pixels and 2D legend bars agree bit-for-bit.
pub fn sample_srgb(id: ColormapId, discrete_bands: u32, t: f32) -> [u8; 3] {
    let lut = build_lut_rgba(id, discrete_bands);
    let t_clamped = if t.is_nan() { 0.0_f32 } else { t.clamp(0.0_f32, 1.0_f32) };
    let idx = ((t_clamped * 255.0_f32).round() as usize).min(LUT_TEXELS - 1);
    let base = idx * 4;
    [lut[base], lut[base + 1], lut[base + 2]]
}

/// Samples the exact quantized byte triplet from
/// `build_lut_rgba_ex(id, discrete_bands, reversed)`.
pub fn sample_srgb_ex(id: ColormapId, discrete_bands: u32, reversed: bool, t: f32) -> [u8; 3] {
    let lut = build_lut_rgba_ex(id, discrete_bands, reversed);
    let t_clamped = if t.is_nan() { 0.0_f32 } else { t.clamp(0.0_f32, 1.0_f32) };
    let idx = ((t_clamped * 255.0_f32).round() as usize).min(LUT_TEXELS - 1);
    let base = idx * 4;
    [lut[base], lut[base + 1], lut[base + 2]]
}

fn min_oklab_distance(lut: &[u8; 256 * 4], target_lab: [f32; 3]) -> f32 {
    let mut min_dist = f32::INFINITY;
    for i in 0..LUT_TEXELS {
        let base = i * 4;
        let dist = oklab_delta_e(rgb_u8_to_oklab([lut[base], lut[base + 1], lut[base + 2]]), target_lab);
        if dist < min_dist {
            min_dist = dist;
        }
    }
    min_dist
}

/// Picks Vibrant Pink (`#FC75B4`) or Acid Lime (`#B9F500`) by maximizing the minimum
/// Oklab `ΔE` across all 256 texels of `id`'s continuous LUT.
pub fn pick_signal_color(id: ColormapId) -> ([u8; 3], &'static str) {
    let lut = build_lut_rgba(id, 0);
    let pink_min = min_oklab_distance(&lut, rgb_u8_to_oklab(VIBRANT_PINK));
    let lime_min = min_oklab_distance(&lut, rgb_u8_to_oklab(ACID_LIME));
    if pink_min >= lime_min {
        (VIBRANT_PINK, VIBRANT_PINK_LABEL)
    } else {
        (ACID_LIME, ACID_LIME_LABEL)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn oklab_roundtrip_and_moreland_center() {
        let samples: &[[f32; 3]] = &[
            [0.0_f32, 0.0_f32, 0.0_f32],
            [1.0_f32, 1.0_f32, 1.0_f32],
            [0.5_f32, 0.5_f32, 0.5_f32],
            [1.0_f32, 0.0_f32, 0.0_f32],
            [0.0_f32, 1.0_f32, 0.0_f32],
            [0.0_f32, 0.0_f32, 1.0_f32],
            [0.0_f32, f32::from(0x4A_u8) / 255.0_f32, f32::from(0xFD_u8) / 255.0_f32],
            [f32::from(0xFE_u8) / 255.0_f32, f32::from(0xC4_u8) / 255.0_f32, f32::from(0x0B_u8) / 255.0_f32],
            [f32::from(0xFC_u8) / 255.0_f32, f32::from(0x75_u8) / 255.0_f32, f32::from(0xB4_u8) / 255.0_f32],
            [f32::from(0xB9_u8) / 255.0_f32, f32::from(0xF5_u8) / 255.0_f32, 0.0_f32],
        ];
        for &[r, g, b] in samples {
            let lab = srgb_to_oklab(r, g, b);
            let out = oklab_to_srgb(lab[0], lab[1], lab[2]);
            assert!((out[0] - r).abs() < 1.0e-4_f32, "r mismatch for [{r}, {g}, {b}]: {out:?}");
            assert!((out[1] - g).abs() < 1.0e-4_f32, "g mismatch for [{r}, {g}, {b}]: {out:?}");
            assert!((out[2] - b).abs() < 1.0e-4_f32, "b mismatch for [{r}, {g}, {b}]: {out:?}");
        }

        assert!(ColormapId::MorelandCoolWarm.is_diverging());
        assert!(!ColormapId::MorelandCoolWarm.is_lstar_monotone());
        assert_eq!(sample_srgb(ColormapId::MorelandCoolWarm, 7, 0.5_f32), [0xDD, 0xDC, 0xDC]);

        let cont_center = sample_srgb(ColormapId::MorelandCoolWarm, 0, 0.5_f32);
        assert!((i32::from(cont_center[0]) - 0xDD).abs() <= 2);
        assert!((i32::from(cont_center[1]) - 0xDC).abs() <= 2);
        assert!((i32::from(cont_center[2]) - 0xDC).abs() <= 2);
    }

    #[test]
    fn pick_signal_color_maximizes_oklab_distance() {
        let pink_lab = rgb_u8_to_oklab(VIBRANT_PINK);
        let lime_lab = rgb_u8_to_oklab(ACID_LIME);
        for id in ColormapId::ALL {
            let lut = build_lut_rgba(id, 0);
            let pink_min = min_oklab_distance(&lut, pink_lab);
            let lime_min = min_oklab_distance(&lut, lime_lab);
            let (rgb, label) = pick_signal_color(id);
            let expected = if pink_min >= lime_min {
                (VIBRANT_PINK, VIBRANT_PINK_LABEL)
            } else {
                (ACID_LIME, ACID_LIME_LABEL)
            };
            assert_eq!((rgb, label), expected, "id={id:?}");
            assert!(pink_min.max(lime_min) > 0.0_f32, "id={id:?}");
        }
        assert_eq!(pick_signal_color(ColormapId::Viridis), (VIBRANT_PINK, VIBRANT_PINK_LABEL));
        assert_eq!(pick_signal_color(ColormapId::GreenWhite), (VIBRANT_PINK, VIBRANT_PINK_LABEL));
    }

    #[test]
    fn ampel_preserves_amber_midpoint() {
        assert!(!ColormapId::Ampel.is_diverging());
        assert!(!ColormapId::Ampel.is_lstar_monotone());
        assert_eq!(sample_srgb(ColormapId::Ampel, 5, 0.5_f32), [0xFE, 0xC4, 0x0B]);

        let cont_mid = sample_srgb(ColormapId::Ampel, 0, 0.5_f32);
        assert!((i32::from(cont_mid[0]) - 0xFE).abs() <= 3);
        assert!((i32::from(cont_mid[1]) - 0xC4).abs() <= 3);
        assert!((i32::from(cont_mid[2]) - 0x0B).abs() <= 3);

        let mid_lab = rgb_u8_to_oklab(cont_mid);
        let chroma = (mid_lab[1] * mid_lab[1] + mid_lab[2] * mid_lab[2]).sqrt();
        assert!(mid_lab[0] > 0.80_f32, "expected bright amber midpoint, got L={}", mid_lab[0]);
        assert!(chroma > 0.14_f32, "expected saturated amber midpoint, got C={chroma}");

        let lut = build_lut_rgba(ColormapId::Ampel, 0);
        for i in 0..LUT_TEXELS {
            assert_eq!(lut[i * 4 + 3], 255_u8);
        }
    }

    #[test]
    fn reversed_lut_mirrors_texels_and_stays_opaque() {
        for id in [ColormapId::Inferno, ColormapId::MorelandCoolWarm] {
            for bands in [0_u32, 16_u32] {
                let fwd = build_lut_rgba(id, bands);
                let rev = build_lut_rgba_ex(id, bands, true);
                let not_rev = build_lut_rgba_ex(id, bands, false);
                assert_eq!(not_rev, fwd, "id={id:?}, bands={bands}");
                for i in 0..LUT_TEXELS {
                    let a = i * 4;
                    let b = (LUT_TEXELS - 1 - i) * 4;
                    assert_eq!(rev[a..a + 4], fwd[b..b + 4], "id={id:?}, bands={bands}, i={i}");
                    assert_eq!(rev[a + 3], 255_u8, "id={id:?}, bands={bands}, i={i}");
                }
            }
            for &t in &[0.0_f32, 0.2_f32, 0.4_f32, 0.6_f32, 0.75_f32, 1.0_f32, 127.0_f32 / 255.0_f32] {
                assert_eq!(
                    sample_srgb_ex(id, 0, true, t),
                    sample_srgb(id, 0, 1.0_f32 - t),
                    "id={id:?}, t={t}"
                );
            }
        }
    }
}
