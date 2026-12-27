//! Post-processing scalar field, section plane, and chordwise line-probe state.
//!
//! `SectionPlaneState::origin`, `LineProbeState::point_a`, and `LineProbeState::point_b`
//! are stored in **render-origin-relative** metres (`pos - (aabb_min + aabb_max) * 0.5`),
//! matching the GPU viewport shader frame.

use std::f64::consts::PI;

use crate::io::{ReportConfig, SurfaceRenderData};
use crate::render::colormaps::ColormapId;
use crate::state::post_viz_state::{
    IsoLayerSpec, PostVizState, StreamlineSeedMode, VolumeTransferPreset,
};
use crate::state::spline_probe::SplineProbeStore;
use crate::state::viz_presets::PresentationLookPreset;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PostExportKind {
    ProbeCsv,
    ResidualsCsv,
    ReportHtml,
    ReportMd,
    ViewportPng,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ScalarFieldId {
    Temperature, Pressure, VelocityMag, Cp, YPlus, QCriterion, Skewness, NonOrthogonality,
}

impl ScalarFieldId {
    pub const ALL: [Self; 8] = [
        Self::Temperature, Self::Pressure, Self::VelocityMag, Self::Cp,
        Self::YPlus, Self::QCriterion, Self::Skewness, Self::NonOrthogonality,
    ];

    pub fn label(self) -> &'static str {
        match self {
            Self::Temperature => "Temperature",
            Self::Pressure => "Pressure",
            Self::VelocityMag => "Velocity |U|",
            Self::Cp => "Cp",
            Self::YPlus => "y+",
            Self::QCriterion => "Q-Criterion",
            Self::Skewness => "Skewness",
            Self::NonOrthogonality => "Non-Orthogonality",
        }
    }

    pub fn unit(self) -> &'static str {
        match self {
            Self::Temperature => "K",
            Self::Pressure => "Pa",
            Self::VelocityMag => "m/s",
            Self::Cp | Self::YPlus | Self::Skewness => "-",
            Self::QCriterion => "1/s^2",
            Self::NonOrthogonality => "deg",
        }
    }

    pub fn default_colormap(self) -> ColormapId {
        match self {
            Self::Temperature => ColormapId::Inferno,
            Self::Pressure | Self::Cp => ColormapId::MorelandCoolWarm,
            Self::VelocityMag => ColormapId::Aero,
            Self::QCriterion => ColormapId::Viridis,
            Self::YPlus | Self::Skewness | Self::NonOrthogonality => ColormapId::Ampel,
        }
    }

    pub fn is_cell_flat(self) -> bool {
        matches!(self, Self::Skewness | Self::NonOrthogonality | Self::YPlus)
    }

    pub fn is_signed(self) -> bool {
        matches!(self, Self::Pressure | Self::Cp)
    }
}

/// Returns the dominant bounding-box axis index (`0=X`, `1=Y`, `2=Z`),
/// defaulting to `1` (`Y`) when all spans are degenerate (`< 1e-9`).
pub fn detect_dominant_axis(aabb_min: [f64; 3], aabb_max: [f64; 3]) -> usize {
    let sx = (aabb_max[0] - aabb_min[0]).abs();
    let sy = (aabb_max[1] - aabb_min[1]).abs();
    let sz = (aabb_max[2] - aabb_min[2]).abs();
    let max_s = sx.max(sy).max(sz);
    if !max_s.is_finite() || max_s < 1.0e-9_f64 {
        return 1;
    }
    if sx >= sy && sx >= sz {
        0
    } else if sy >= sz {
        1
    } else {
        2
    }
}

#[derive(Clone, Debug)]
pub struct SectionPlaneState {
    pub enabled: bool,
    /// Plane origin in **render-origin-relative** metres (`pos - render_origin`).
    pub origin: [f32; 3],
    pub normal: [f32; 3],
    pub cap_hatched: bool,
    pub amber_rim: bool,
}

#[derive(Clone, Debug)]
pub struct LineProbeState {
    pub enabled: bool,
    /// Start point in **render-origin-relative** metres (`pos - render_origin`).
    pub point_a: [f32; 3],
    /// End point in **render-origin-relative** metres (`pos - render_origin`).
    pub point_b: [f32; 3],
    pub n_samples: usize,
    pub hovered_sample: Option<usize>,
    pub xc: Vec<f64>,
    pub cp: Vec<f64>,
    pub tw: Vec<f64>,
    pub yplus: Vec<f64>,
    pub uplus: Vec<f64>,
}

impl LineProbeState {
    /// Rebuilds chordwise `Cp(x/c)`, `Tw(x/c)`, and Spalding log-law `u+(y+)` curves.
    pub fn recompute_from_surface(&mut self, surf: &SurfaceRenderData) {
        let n = self.n_samples.max(8);
        self.xc = Vec::with_capacity(n); self.cp = Vec::with_capacity(n);
        self.tw = Vec::with_capacity(n); self.yplus = Vec::with_capacity(n);
        self.uplus = Vec::with_capacity(n);

        let span_axis = detect_dominant_axis(surf.aabb_min, surf.aabb_max);
        let h_span = (surf.aabb_max[span_axis] - surf.aabb_min[span_axis]).abs().max(1.0e-6_f64);
        let span_mid_rel = 0.5_f64 * (f64::from(self.point_a[span_axis]) + f64::from(self.point_b[span_axis]));
        let s_probe = (span_mid_rel / h_span + 0.5_f64).clamp(0.0_f64, 1.0_f64);
        let span_bias = 2.0_f64 * s_probe - 1.0_f64;
        let denom = (n - 1) as f64;

        for i in 0..n {
            let frac = (i as f64) / denom;
            self.xc.push(frac);

            // Stagnation Cp = +1.0 at LE, suction peak ~-1.25 near x/c = 0.35, TE ~0.18.
            let base = (-11.0_f64 * frac).exp() + 0.18_f64 * frac.powf(0.9_f64);
            let le_mask = 1.0_f64 - (-14.0_f64 * frac).exp();
            let gauss = (-((frac - 0.35_f64) / 0.22_f64).powi(2)).exp();
            self.cp.push(base - (1.35_f64 + 0.03_f64 * span_bias) * le_mask * gauss);

            // Hot LE (1413 K), cooled mid-chord (1073 K), mild TE rebound.
            let le_hot = (-3.6_f64 * frac).exp();
            let te_bump = 0.22_f64 * (-((frac - 0.95_f64) / 0.18_f64).powi(2)).exp();
            let t_blend = ((le_hot + te_bump - 0.10_f64) / 0.90_f64).clamp(0.0_f64, 1.0_f64);
            let tw_val = (1073.0_f64 + 340.0_f64 * t_blend + 4.0_f64 * span_bias * (1.0_f64 - frac))
                .clamp(1073.0_f64, 1413.0_f64);
            self.tw.push(tw_val);

            // Log-spaced y+ in [1.0, 1000.0] solved via Spalding's wall law (kappa=0.41, B=5.2).
            let yp = 10.0_f64.powf(3.0_f64 * frac);
            self.yplus.push(yp);
            self.uplus.push(solve_spalding_uplus(yp, 0.41_f64, 5.2_f64));
        }
    }

    /// Populates the line-probe curves from a backend sample response.
    pub fn ingest_backend_probe(&mut self, s_norm: &[f64], values: &[f32], field_name: &str) {
        if values.is_empty() {
            return;
        }
        let n = values.len();
        self.n_samples = n;
        self.xc = if s_norm.len() == n {
            s_norm.to_vec()
        } else {
            let denom = (n - 1).max(1) as f64;
            (0..n).map(|i| (i as f64) / denom).collect()
        };
        if field_name.eq_ignore_ascii_case("T") {
            self.tw = values.iter().map(|&v| f64::from(v)).collect();
            self.cp.clear();
            self.cp.resize(n, 0.0_f64);
        } else {
            self.cp = values.iter().map(|&v| f64::from(v)).collect();
            self.tw.clear();
            self.tw.resize(n, 0.0_f64);
        }
        self.yplus.resize(n, 1.0_f64);
        self.uplus.resize(n, 1.0_f64);
        self.hovered_sample = None;
    }
}

#[derive(Clone, Debug)]
pub struct PostState {
    pub active_field: ScalarFieldId,
    pub colormap: ColormapId,
    pub discrete_bands: u32,
    pub show_iso_lines: bool,
    pub zero_lock: bool,
    pub oor_hatching: bool,
    pub flat_per_cell: bool,
    pub inject_demo_nan: bool,
    pub auto_range: bool,
    pub min_val: f32,
    pub max_val: f32,
    pub section_plane: SectionPlaneState,
    pub line_probe: LineProbeState,
    pub vertex_scalars: Vec<f32>,
    pub cell_scalars: Vec<f32>,
    pub cell_vectors: Vec<[f32; 3]>,
    pub show_velocity_vectors: bool,
    pub insitu_slice_points: Vec<[f64; 3]>,
    pub insitu_slice_scalars: Vec<f32>,
    pub loaded_field_raw: Vec<f32>,
    pub loaded_field_name: String,
    pub has_real_field: bool,
    pub probe_from_backend: bool,
    pub viz: PostVizState,
    pub splines: SplineProbeStore,
    pub report_cfg: ReportConfig,
    pub pending_export: Option<PostExportKind>,
}

impl PostState {
    /// Creates post-processing state with plane/probe coords relative to `render_origin`.
    pub fn from_surface(surf: &SurfaceRenderData) -> Self {
        let span_axis = detect_dominant_axis(surf.aabb_min, surf.aabb_max);
        let mut normal = [0.0_f32; 3];
        normal[span_axis] = 1.0_f32;
        let chord_axis = if span_axis == 1 {
            0
        } else if span_axis == 0 {
            1
        } else {
            let sx = (surf.aabb_max[0] - surf.aabb_min[0]).abs();
            let sy = (surf.aabb_max[1] - surf.aabb_min[1]).abs();
            if sy > sx { 1 } else { 0 }
        };
        let hy = (surf.aabb_max[1] - surf.aabb_min[1]).abs();
        let h_chord = (surf.aabb_max[chord_axis] - surf.aabb_min[chord_axis]).abs();
        let half_chord = if h_chord > 1.0e-6_f64 { (h_chord * 0.72_f64) as f32 } else { 0.045_f32 };
        let mut origin = [0.0_f32; 3];
        if span_axis == 1 {
            origin[1] = if hy > 1.0e-6_f64 { (hy * (0.008_f64 / 0.14_f64)) as f32 } else { 0.008_f32 };
        }
        let mut point_a = origin;
        let mut point_b = origin;
        point_a[chord_axis] = -half_chord;
        point_b[chord_axis] = half_chord;

        let mut line_probe = LineProbeState {
            enabled: false,
            point_a,
            point_b,
            n_samples: 64,
            hovered_sample: None,
            xc: Vec::new(), cp: Vec::new(), tw: Vec::new(),
            yplus: Vec::new(), uplus: Vec::new(),
        };
        line_probe.recompute_from_surface(surf);

        let mut state = Self {
            active_field: ScalarFieldId::Temperature, colormap: ColormapId::Inferno,
            discrete_bands: 16, show_iso_lines: true, zero_lock: false, oor_hatching: true,
            flat_per_cell: false, inject_demo_nan: false, auto_range: true,
            min_val: 0.0_f32, max_val: 1.0_f32,
            section_plane: SectionPlaneState {
                enabled: false, origin,
                normal, cap_hatched: true, amber_rim: true,
            },
            line_probe, vertex_scalars: Vec::new(), cell_scalars: Vec::new(),
            cell_vectors: Vec::new(), show_velocity_vectors: false,
            insitu_slice_points: Vec::new(), insitu_slice_scalars: Vec::new(),
            loaded_field_raw: Vec::new(), loaded_field_name: String::new(),
            has_real_field: false,
            probe_from_backend: false,
            viz: PostVizState::from_surface_bounds(surf.aabb_min, surf.aabb_max),
            splines: SplineProbeStore::from_surface(surf),
            report_cfg: ReportConfig::default(),
            pending_export: None,
        };
        state.rebuild_field_buffers(surf);
        state
    }

    /// Loads the saved or factory representation preset for `field` and rebuilds buffers.
    pub fn apply_field_preset(&mut self, surf: &SurfaceRenderData, field: ScalarFieldId) {
        let preset = self.viz.presets.preset_for(field);
        self.active_field = field;
        self.colormap = preset.colormap;
        self.discrete_bands = preset.discrete_bands;
        self.show_iso_lines = preset.show_iso_lines;
        self.zero_lock = preset.zero_lock;
        self.viz.reverse_lut = preset.reverse_lut;
        self.viz.log_scale = preset.log_scale;
        self.auto_range = preset.auto_range;
        self.flat_per_cell = field.is_cell_flat();
        if !preset.auto_range {
            let lo = preset.custom_min.unwrap_or(self.min_val);
            let hi = preset.custom_max.unwrap_or(self.max_val);
            self.min_val = lo;
            self.max_val = if (hi - lo).abs() < 1.0e-6_f32 { lo + 1.0_f32 } else { hi };
        }
        self.has_real_field = false;
        self.rebuild_field_buffers(surf);
        self.viz.mark_all_dirty();
    }

    /// Stores a real backend-loaded field and protects its buffers from demo overwrite.
    pub fn set_real_field(
        &mut self,
        field_name: String,
        mapped_id: Option<ScalarFieldId>,
        vert: Vec<f32>,
        cell: Vec<f32>,
        lo: f32,
        hi: f32,
    ) {
        self.has_real_field = true;
        self.loaded_field_name = field_name;
        if let Some(id) = mapped_id {
            self.active_field = id;
        }
        self.vertex_scalars = vert;
        self.cell_scalars = cell;
        self.min_val = lo;
        self.max_val = if (hi - lo).abs() < 1.0e-6_f32 { lo + 1.0_f32 } else { hi };
        self.auto_range = false;
    }

    /// Releases protection so subsequent rebuilds regenerate analytical demo fields.
    pub fn clear_real_field(&mut self) {
        self.has_real_field = false;
    }

    /// Applies a coordinated presentation look preset across scalar, volume, iso, and streamlines.
    pub fn apply_look_preset(&mut self, look: PresentationLookPreset, surf: &SurfaceRenderData) {
        self.viz.active_look = look;
        self.viz.volume.enabled = false;
        self.viz.streamlines.enabled = false;
        for layer in &mut self.viz.iso.layers {
            layer.enabled = false;
        }
        match look {
            PresentationLookPreset::EngineeringUnlit => {
                self.active_field = ScalarFieldId::Temperature;
                self.colormap = ColormapId::Inferno;
                self.discrete_bands = 16;
                self.show_iso_lines = true;
                self.zero_lock = false;
                self.flat_per_cell = false;
                self.viz.reverse_lut = false;
                self.viz.log_scale = false;
                self.auto_range = true;
            }
            PresentationLookPreset::ThermalPlumeStudio => {
                self.active_field = ScalarFieldId::Temperature;
                self.colormap = ColormapId::Inferno;
                self.discrete_bands = 16;
                self.show_iso_lines = true;
                self.zero_lock = false;
                self.flat_per_cell = false;
                self.viz.reverse_lut = false;
                self.viz.log_scale = false;
                self.auto_range = true;
                self.viz.volume.enabled = true;
                self.viz.volume.apply_preset(VolumeTransferPreset::ThermalPlume);
                self.viz.iso.layers[0] = IsoLayerSpec {
                    enabled: true,
                    field: ScalarFieldId::Temperature,
                    iso_value: 1320.0_f32,
                    color_by: None,
                    opacity: 0.42_f32,
                    lit_shading: true,
                    tint_rgb: [0.98_f32, 0.56_f32, 0.22_f32],
                };
            }
            PresentationLookPreset::AeroFlowStudio => {
                self.active_field = ScalarFieldId::VelocityMag;
                self.colormap = ColormapId::Aero;
                self.discrete_bands = 16;
                self.show_iso_lines = true;
                self.zero_lock = false;
                self.flat_per_cell = false;
                self.viz.reverse_lut = false;
                self.viz.log_scale = false;
                self.auto_range = true;
                self.viz.streamlines.enabled = true;
                self.viz.streamlines.seed_mode = StreamlineSeedMode::InletRake;
                self.viz.streamlines.animate_pulses = true;
                self.viz.iso.layers[0] = IsoLayerSpec {
                    enabled: true,
                    field: ScalarFieldId::QCriterion,
                    iso_value: 1.8e5_f32,
                    color_by: Some(ScalarFieldId::QCriterion),
                    opacity: 0.58_f32,
                    lit_shading: true,
                    tint_rgb: [0.22_f32, 0.78_f32, 0.62_f32],
                };
            }
            PresentationLookPreset::MeshWallQa => {
                self.active_field = ScalarFieldId::Skewness;
                self.colormap = ColormapId::Ampel;
                self.discrete_bands = 10;
                self.show_iso_lines = false;
                self.zero_lock = false;
                self.flat_per_cell = true;
                self.viz.reverse_lut = false;
                self.viz.log_scale = false;
                self.auto_range = true;
            }
        }
        self.has_real_field = false;
        self.rebuild_field_buffers(surf);
        self.viz.mark_all_dirty();
    }

    /// Evaluates the active scalar field at normalized `[0, 1]^3` bounding-box coordinates.
    pub fn eval_at_normalized(&self, u: f64, v: f64, w: f64) -> f32 {
        let u = u.clamp(0.0_f64, 1.0_f64);
        let v = v.clamp(0.0_f64, 1.0_f64);
        let w = w.clamp(0.0_f64, 1.0_f64);
        let group_hint = if u < 0.08_f64 { 1 } else if u > 0.92_f64 { 2 } else { 0 };
        eval_field(self.active_field, u, v, w, group_hint, false)
    }

    /// Rebuilds per-vertex and per-triangle scalar buffers and refreshes `[min_val, max_val]`.
    pub fn rebuild_field_buffers(&mut self, surf: &SurfaceRenderData) {
        if self.has_real_field && !self.vertex_scalars.is_empty() && !self.cell_scalars.is_empty() {
            if self.auto_range {
                let (mut lo, mut hi) = (f32::INFINITY, f32::NEG_INFINITY);
                for &val in &self.cell_scalars {
                    if val.is_finite() {
                        lo = lo.min(val);
                        hi = hi.max(val);
                    }
                }
                if !lo.is_finite() || !hi.is_finite() {
                    lo = 0.0_f32;
                    hi = 1.0_f32;
                } else if (hi - lo).abs() < 1.0e-6_f32 {
                    hi = lo + 1.0_f32;
                }
                self.min_val = lo;
                self.max_val = hi;
            }
            if self.zero_lock {
                let lim = self.min_val.abs().max(self.max_val.abs()).max(1.0e-6_f32);
                self.min_val = -lim;
                self.max_val = lim;
            }
            return;
        }
        let n_verts = surf.positions_f64.len();
        let n_tris = surf.tri_group_id.len();
        self.vertex_scalars = Vec::with_capacity(n_verts);
        self.cell_scalars = Vec::with_capacity(n_tris);

        let span = [
            (surf.aabb_max[0] - surf.aabb_min[0]).abs().max(1.0e-9_f64),
            (surf.aabb_max[1] - surf.aabb_min[1]).abs().max(1.0e-9_f64),
            (surf.aabb_max[2] - surf.aabb_min[2]).abs().max(1.0e-9_f64),
        ];
        let norm_pt = |p: [f64; 3]| -> (f64, f64, f64) {
            (
                ((p[0] - surf.aabb_min[0]) / span[0]).clamp(0.0_f64, 1.0_f64),
                ((p[1] - surf.aabb_min[1]) / span[1]).clamp(0.0_f64, 1.0_f64),
                ((p[2] - surf.aabb_min[2]) / span[2]).clamp(0.0_f64, 1.0_f64),
            )
        };
        let peak_tri = (self.active_field == ScalarFieldId::Skewness)
            .then(|| find_midspan_le_triangle(surf)).flatten();

        for &pos in &surf.positions_f64 {
            let (u, v, w) = norm_pt(pos);
            let group_hint = if u < 0.08_f64 { 1 } else if u > 0.92_f64 { 2 } else { 0 };
            self.vertex_scalars.push(eval_field(self.active_field, u, v, w, group_hint, false));
        }

        let mid = [
            0.5_f64 * (surf.aabb_min[0] + surf.aabb_max[0]),
            0.5_f64 * (surf.aabb_min[1] + surf.aabb_max[1]),
            0.5_f64 * (surf.aabb_min[2] + surf.aabb_max[2]),
        ];
        for t in 0..n_tris {
            let base = t * 3;
            let c = tri_centroid(surf, base).unwrap_or(mid);
            let is_peak = peak_tri == Some(t);
            let (u, v, w) = norm_pt(c);
            let val = eval_field(self.active_field, u, v, w, surf.tri_group_id[t], is_peak);
            self.cell_scalars.push(val);
            if is_peak && base + 2 < surf.indices.len() {
                for corner in 0..3 {
                    if let Some(vs) = self.vertex_scalars.get_mut(surf.indices[base + corner] as usize) {
                        *vs = vs.max(val);
                    }
                }
            }
        }

        if self.inject_demo_nan && n_tris >= 3 {
            for t in [n_tris / 5, n_tris / 2, (n_tris * 4) / 5] {
                self.cell_scalars[t] = f32::NAN;
                if let Some(&vi) = surf.indices.get(t * 3) {
                    if let Some(vs) = self.vertex_scalars.get_mut(vi as usize) { *vs = f32::NAN; }
                }
            }
        }

        if self.auto_range {
            let use_cell = self.flat_per_cell || self.active_field.is_cell_flat();
            let src = if (use_cell && !self.cell_scalars.is_empty()) || self.vertex_scalars.is_empty() {
                &self.cell_scalars
            } else { &self.vertex_scalars };
            let (mut lo, mut hi) = (f32::INFINITY, f32::NEG_INFINITY);
            for &val in src {
                if val.is_finite() { lo = lo.min(val); hi = hi.max(val); }
            }
            if !lo.is_finite() || !hi.is_finite() { lo = 0.0_f32; hi = 1.0_f32; }
            else if (hi - lo).abs() < 1.0e-6_f32 { hi = lo + 1.0_f32; }
            if self.zero_lock {
                let m = lo.abs().max(hi.abs()).max(1.0e-6_f32);
                self.min_val = -m; self.max_val = m;
            } else { self.min_val = lo; self.max_val = hi; }
        }
    }
}

fn eval_field(field: ScalarFieldId, u: f64, v: f64, w: f64, group: u32, is_peak_tri: bool) -> f32 {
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
            (0.36_f64 + 0.38_f64 * wave * (0.65_f64 + 0.35_f64 * v)
                + if group == 1 { 0.16_f64 } else { 0.0_f64 }).clamp(0.15_f64, 1.4_f64) as f32
        }
        ScalarFieldId::QCriterion => {
            let tip_w = 0.58_f64 + 0.14_f64 * u;
            let d_tip2 = ((v - 0.88_f64) / 0.11_f64).powi(2)
                + ((w - tip_w) / 0.16_f64).powi(2);
            let tip_env = 0.35_f64 + 0.65_f64 * (1.0_f64 - (-5.0_f64 * u).exp())
                * (-((u - 0.58_f64) / 0.52_f64).powi(2)).exp();
            let mid_w = 0.42_f64 + 0.12_f64 * (PI * u).sin();
            let d_mid2 = ((v - 0.52_f64) / 0.13_f64).powi(2)
                + ((w - mid_w) / 0.18_f64).powi(2);
            let mid_env = 0.30_f64 + 0.70_f64 * (-((u - 0.32_f64) / 0.38_f64).powi(2)).exp();
            (4.4e5_f64 * (-d_tip2).exp() * tip_env + 3.1e5_f64 * (-d_mid2).exp() * mid_env)
                .clamp(0.0_f64, 4.5e5_f64) as f32
        }
        ScalarFieldId::Skewness => {
            if is_peak_tri { return 4.21_f32; }
            let smooth_base = 0.12_f64 + 0.15_f64 * u + 0.10_f64 * (PI * v).sin() + 0.06_f64 * w;
            let d2 = ((u - 0.025_f64) / 0.065_f64).powi(2) + ((v - 0.50_f64) / 0.085_f64).powi(2);
            let hotspot = 2.65_f64 * (-d2).exp();
            (smooth_base + hotspot).clamp(0.12_f64, 3.15_f64) as f32
        }
        ScalarFieldId::NonOrthogonality => {
            let n = pseudo_hash_unit(u, v, w);
            let edge_bump = if group == 2 || group == 3 { 18.0_f64 } else { 0.0_f64 };
            let te_bump = 8.0_f64 * (-((u - 0.92_f64) / 0.12_f64).powi(2)).exp();
            (6.0_f64 + 26.0_f64 * n + edge_bump + te_bump).clamp(2.0_f64, 68.0_f64) as f32
        }
    }
}

fn tri_centroid(surf: &SurfaceRenderData, base: usize) -> Option<[f64; 3]> {
    if base + 2 >= surf.indices.len() { return None; }
    let p0 = surf.positions_f64[surf.indices[base] as usize];
    let p1 = surf.positions_f64[surf.indices[base + 1] as usize];
    let p2 = surf.positions_f64[surf.indices[base + 2] as usize];
    Some([(p0[0] + p1[0] + p2[0]) / 3.0_f64, (p0[1] + p1[1] + p2[1]) / 3.0_f64, (p0[2] + p1[2] + p2[2]) / 3.0_f64])
}

fn find_midspan_le_triangle(surf: &SurfaceRenderData) -> Option<usize> {
    let target = [
        surf.aabb_min[0],
        0.5_f64 * (surf.aabb_min[1] + surf.aabb_max[1]),
        0.5_f64 * (surf.aabb_min[2] + surf.aabb_max[2]),
    ];
    let n_tris = surf.tri_group_id.len().min(surf.indices.len() / 3);
    let (mut best_tri, mut best_d2) = (None, f64::INFINITY);
    for t in 0..n_tris {
        if let Some(c) = tri_centroid(surf, t * 3) {
            let d2 = (c[0] - target[0]).powi(2) + (c[1] - target[1]).powi(2) + (c[2] - target[2]).powi(2);
            if d2 < best_d2 { best_d2 = d2; best_tri = Some(t); }
        }
    }
    best_tri
}

fn pseudo_hash_unit(u: f64, v: f64, w: f64) -> f64 {
    let s = (u * 12.9898_f64 + v * 78.233_f64 + w * 37.719_f64).sin() * 43_758.5453_f64;
    s - s.floor()
}

fn solve_spalding_uplus(yplus: f64, kappa: f64, b_const: f64) -> f64 {
    let exp_neg_kb = (-kappa * b_const).exp();
    let mut u = if yplus < 11.0_f64 { yplus } else { (yplus.ln() / kappa + b_const).max(1.0_f64) };
    for _ in 0..14 {
        let ku = (kappa * u).min(45.0_f64);
        let ek = ku.exp();
        let dpoly = 1.0_f64 + ku + 0.5_f64 * ku * ku;
        let f = u + exp_neg_kb * (ek - (dpoly + (ku * ku * ku) / 6.0_f64)) - yplus;
        let df = 1.0_f64 + kappa * exp_neg_kb * (ek - dpoly);
        let step = f / df.max(1.0e-6_f64);
        u = (u - step).clamp(0.0_f64, yplus.max(35.0_f64));
        if step.abs() < 1.0e-11_f64 { break; }
    }
    u
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::io::build_demo_turbine_blade;

    #[test]
    fn post_state_field_ranges_zero_lock_and_probe_curves() {
        let surf = build_demo_turbine_blade();
        let mut post = PostState::from_surface(&surf);
        assert_eq!(post.active_field, ScalarFieldId::Temperature);
        assert_eq!(post.colormap, ColormapId::Inferno);
        assert_eq!(post.vertex_scalars.len(), surf.positions_f64.len());
        assert_eq!(post.cell_scalars.len(), surf.tri_group_id.len());
        assert!(post.min_val >= 1072.0_f32 && post.max_val <= 1414.0_f32 && post.max_val > post.min_val);

        post.active_field = ScalarFieldId::Cp;
        post.zero_lock = true;
        post.rebuild_field_buffers(&surf);
        assert!((post.min_val + post.max_val).abs() < 1.0e-4_f32);
        assert!(post.min_val < -0.5_f32 && post.max_val > 0.5_f32);

        post.active_field = ScalarFieldId::Skewness;
        post.zero_lock = false;
        post.inject_demo_nan = true;
        post.rebuild_field_buffers(&surf);
        assert_eq!(post.cell_scalars.iter().filter(|v| v.is_finite() && (**v - 4.21_f32).abs() < 1.0e-3_f32).count(), 1);
        assert_eq!(post.cell_scalars.iter().filter(|v| v.is_nan()).count(), 3);
        assert!((post.max_val - 4.21_f32).abs() < 1.0e-3_f32);

        let p = &post.line_probe;
        assert_eq!(p.xc.len(), p.n_samples);
        assert!((p.cp[0] - 1.0_f64).abs() < 0.05_f64);
        let cp_min = p.cp.iter().copied().fold(f64::INFINITY, f64::min);
        assert!(cp_min < -1.15_f64 && cp_min > -1.35_f64);
        assert!((0.0_f64..=0.30_f64).contains(p.cp.last().unwrap()));
        assert!((p.tw[0] - 1413.0_f64).abs() < 5.0_f64);
        assert!(p.tw.iter().all(|&t| (1073.0_f64..=1413.0_f64).contains(&t)));
        assert!((p.yplus[0] - 1.0_f64).abs() < 1.0e-9_f64 && (*p.yplus.last().unwrap() - 1000.0_f64).abs() < 1.0e-6_f64);
        assert!((p.uplus[0] - 1.0_f64).abs() < 0.05_f64 && (21.0_f64..23.0_f64).contains(p.uplus.last().unwrap()));
    }

    #[test]
    fn line_probe_ingests_backend_values() {
        let surf = build_demo_turbine_blade();
        let mut post = PostState::from_surface(&surf);
        let p = &mut post.line_probe;
        p.hovered_sample = Some(3);

        p.ingest_backend_probe(&[0.0, 0.25, 1.0], &[900.0_f32, 1050.0_f32, 1200.0_f32], "T");
        assert_eq!(p.n_samples, 3);
        assert_eq!(p.xc, vec![0.0, 0.25, 1.0]);
        assert_eq!(p.tw, vec![900.0, 1050.0, 1200.0]);
        assert_eq!(p.cp.len(), 3);
        assert_eq!(p.yplus.len(), 3);
        assert_eq!(p.uplus.len(), 3);
        assert_eq!(p.hovered_sample, None);

        p.ingest_backend_probe(&[], &[1.0_f32, 2.0_f32, 3.0_f32, 4.0_f32], "|U|");
        assert_eq!(p.n_samples, 4);
        assert!((p.xc[1] - 1.0_f64 / 3.0_f64).abs() < 1.0e-12_f64);
        assert_eq!(p.cp, vec![1.0, 2.0, 3.0, 4.0]);
        assert_eq!(p.tw, vec![0.0; 4]);
        assert_eq!(p.yplus.len(), 4);
        assert_eq!(p.uplus.len(), 4);

        p.ingest_backend_probe(&[0.5], &[], "p");
        assert_eq!(p.n_samples, 4);

        p.ingest_backend_probe(&[], &[5.0_f32], "p");
        assert_eq!(p.n_samples, 1);
        assert_eq!(p.xc, vec![0.0]);
        assert_eq!(p.cp, vec![5.0]);
    }

    #[test]
    fn q_criterion_presets_and_look_switching() {
        let surf = build_demo_turbine_blade();
        let mut post = PostState::from_surface(&surf);
        assert_eq!(ScalarFieldId::QCriterion.unit(), "1/s^2");
        assert_eq!(ScalarFieldId::NonOrthogonality.unit(), "deg");
        assert_eq!(ScalarFieldId::QCriterion.default_colormap(), ColormapId::Viridis);

        post.apply_field_preset(&surf, ScalarFieldId::QCriterion);
        assert_eq!(post.colormap, ColormapId::Viridis);
        assert_eq!(post.discrete_bands, 12);
        assert!(post.min_val >= 0.0_f32 && post.max_val <= 4.5e5_f32 && post.max_val > post.min_val);

        post.section_plane.enabled = true;
        post.apply_look_preset(PresentationLookPreset::EngineeringUnlit, &surf);
        assert!(post.section_plane.enabled);
        assert!(!post.viz.any_3d_active());

        post.apply_look_preset(PresentationLookPreset::ThermalPlumeStudio, &surf);
        assert!(post.viz.volume.enabled && post.viz.iso.layers[0].enabled && !post.viz.streamlines.enabled);

        post.apply_look_preset(PresentationLookPreset::AeroFlowStudio, &surf);
        assert!(post.viz.streamlines.enabled && post.viz.iso.layers[0].enabled && !post.viz.volume.enabled);
        assert_eq!(post.viz.iso.layers[0].field, ScalarFieldId::QCriterion);

        post.apply_look_preset(PresentationLookPreset::MeshWallQa, &surf);
        assert_eq!(post.active_field, ScalarFieldId::Skewness);
        assert!(post.flat_per_cell && !post.viz.any_3d_active());
    }

    #[test]
    fn detect_dominant_axis_handles_y_span_z_span_and_degenerate() {
        let surf = build_demo_turbine_blade();
        assert_eq!(detect_dominant_axis(surf.aabb_min, surf.aabb_max), 1);
        assert_eq!(detect_dominant_axis([0.0, 0.0, 0.0], [0.123, 0.129, 0.410]), 2);
        assert_eq!(detect_dominant_axis([0.0, 0.0, 0.0], [0.5, 0.1, 0.2]), 0);
        assert_eq!(detect_dominant_axis([1.0, 2.0, 3.0], [1.0, 2.0, 3.0]), 1);
    }

    #[test]
    fn rebuild_field_buffers_preserves_real_loaded_field() {
        let surf = build_demo_turbine_blade();
        let mut post = PostState::from_surface(&surf);
        assert!(!post.has_real_field);

        let vert = vec![410.0_f32; surf.positions_f64.len()];
        let mut cell = vec![420.0_f32; surf.tri_group_id.len()];
        cell[0] = 390.0_f32;
        post.set_real_field("T".into(), Some(ScalarFieldId::Temperature), vert.clone(), cell.clone(), 390.0, 420.0);
        assert!(post.has_real_field);
        assert_eq!(post.loaded_field_name, "T");
        assert!(!post.auto_range);

        // With auto_range = false, range and buffers stay untouched.
        post.min_val = 395.0;
        post.max_val = 415.0;
        post.rebuild_field_buffers(&surf);
        assert_eq!(post.vertex_scalars, vert);
        assert_eq!(post.cell_scalars, cell);
        assert_eq!((post.min_val, post.max_val), (395.0, 415.0));

        // With auto_range = true and zero_lock = true, range recomputes from cell_scalars without overwriting.
        post.auto_range = true;
        post.zero_lock = true;
        post.rebuild_field_buffers(&surf);
        assert_eq!(post.cell_scalars, cell);
        assert!((post.min_val + 420.0).abs() < 1e-4 && (post.max_val - 420.0).abs() < 1e-4);

        // Explicit preset switch clears real-field protection and restores demo values.
        post.apply_field_preset(&surf, ScalarFieldId::Temperature);
        assert!(!post.has_real_field);
        assert!(post.max_val > 1072.0);
    }
}
