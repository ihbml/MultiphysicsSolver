//! 3D post-processing visualization state: slice planes, isosurfaces, volume rendering,
//! streamlines, animation playback, and representation presets.

use crate::state::post_state::ScalarFieldId;
use crate::state::viz_presets::{PresentationLookPreset, RepresentationPresetStore};

/// Independent slice plane definition stored in render-origin-relative metres.
#[derive(Clone, Debug, PartialEq)]
pub struct ExtraSlicePlane {
    pub enabled: bool,
    pub label: String,
    pub origin: [f32; 3],
    pub normal: [f32; 3],
    pub yaw_deg: f32,
    pub pitch_deg: f32,
    pub clip_surface: bool,
    pub opacity: f32,
    pub show_contours: bool,
}

impl ExtraSlicePlane {
    /// Recomputes unit `normal` from `yaw_deg` and `pitch_deg`.
    ///
    /// Convention: `(yaw=0, pitch=90)` -> `+Y`, `(yaw=90, pitch=0)` -> `+X`,
    /// `(yaw=0, pitch=0)` -> `+Z`.
    pub fn update_normal_from_angles(&mut self) {
        let yaw = self.yaw_deg.to_radians();
        let pitch = self.pitch_deg.to_radians();
        let cp = pitch.cos();
        let nx = cp * yaw.sin();
        let ny = pitch.sin();
        let nz = cp * yaw.cos();
        let len = (nx * nx + ny * ny + nz * nz).sqrt().max(1.0e-6_f32);
        self.normal = [nx / len, ny / len, nz / len];
    }
}

/// Single scalar isosurface layer specification.
#[derive(Clone, Debug, PartialEq)]
pub struct IsoLayerSpec {
    pub enabled: bool,
    pub field: ScalarFieldId,
    pub iso_value: f32,
    pub color_by: Option<ScalarFieldId>,
    pub opacity: f32,
    pub lit_shading: bool,
    pub tint_rgb: [f32; 3],
}

/// Multi-layer isosurface rendering configuration.
#[derive(Clone, Debug, PartialEq)]
pub struct IsoSurfaceState {
    pub layers: [IsoLayerSpec; 3],
    pub show_wire: bool,
}

/// Transfer-function presets for direct volumetric ray marching.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum VolumeTransferPreset {
    ThermalPlume,
    WakeCloud,
    VortexCore,
    FullField,
}

impl VolumeTransferPreset {
    pub const ALL: [Self; 4] = [
        Self::ThermalPlume,
        Self::WakeCloud,
        Self::VortexCore,
        Self::FullField,
    ];

    pub fn label(self) -> &'static str {
        match self {
            Self::ThermalPlume => "Thermal Plume",
            Self::WakeCloud => "Wake Cloud",
            Self::VortexCore => "Vortex Core",
            Self::FullField => "Full Field",
        }
    }
}

/// Volumetric rendering state and transfer-function parameters.
#[derive(Clone, Debug, PartialEq)]
pub struct VolumeRenderState {
    pub enabled: bool,
    pub field: ScalarFieldId,
    pub preset: VolumeTransferPreset,
    pub density_scale: f32,
    pub threshold_low: f32,
    pub threshold_high: f32,
    pub gamma: f32,
    pub step_count: u32,
    pub show_bounds_wire: bool,
}

impl VolumeRenderState {
    /// Applies transfer-function defaults matching `p`.
    pub fn apply_preset(&mut self, p: VolumeTransferPreset) {
        self.preset = p;
        match p {
            VolumeTransferPreset::ThermalPlume => {
                self.field = ScalarFieldId::Temperature;
                self.density_scale = 2.6_f32;
                self.threshold_low = 0.25_f32;
                self.threshold_high = 0.95_f32;
                self.gamma = 1.25_f32;
            }
            VolumeTransferPreset::WakeCloud => {
                self.field = ScalarFieldId::VelocityMag;
                self.density_scale = 1.9_f32;
                self.threshold_low = 0.12_f32;
                self.threshold_high = 0.85_f32;
                self.gamma = 1.10_f32;
            }
            VolumeTransferPreset::VortexCore => {
                self.field = ScalarFieldId::QCriterion;
                self.density_scale = 3.2_f32;
                self.threshold_low = 0.30_f32;
                self.threshold_high = 0.98_f32;
                self.gamma = 1.40_f32;
            }
            VolumeTransferPreset::FullField => {
                self.density_scale = 1.2_f32;
                self.threshold_low = 0.0_f32;
                self.threshold_high = 1.0_f32;
                self.gamma = 1.0_f32;
            }
        }
    }
}

/// Seeding strategy for 3D flow streamlines / ribbons.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum StreamlineSeedMode {
    InletRake,
    LeadingEdge,
    SelectedPatch,
    SectionPlane,
}

impl StreamlineSeedMode {
    pub const ALL: [Self; 4] = [
        Self::InletRake,
        Self::LeadingEdge,
        Self::SelectedPatch,
        Self::SectionPlane,
    ];

    pub fn label(self) -> &'static str {
        match self {
            Self::InletRake => "Inlet Rake",
            Self::LeadingEdge => "Leading Edge",
            Self::SelectedPatch => "Selected Patch",
            Self::SectionPlane => "Section Plane",
        }
    }
}

/// 3D streamline / ribbon integration and pulse animation settings.
#[derive(Clone, Debug, PartialEq)]
pub struct StreamlineState {
    pub enabled: bool,
    pub seed_mode: StreamlineSeedMode,
    pub n_lines: usize,
    pub max_steps: usize,
    pub ribbon_width_factor: f32,
    pub animate_pulses: bool,
    pub pulse_speed: f32,
    pub color_by_speed: bool,
}

/// Playback mode driving the post-processing animation controller.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AnimationMode {
    FlowPulses,
    TransientTimes,
    PlaneSweep,
    IsoSweep,
    Turntable,
}

impl AnimationMode {
    pub const ALL: [Self; 5] = [
        Self::FlowPulses,
        Self::TransientTimes,
        Self::PlaneSweep,
        Self::IsoSweep,
        Self::Turntable,
    ];

    pub fn label(self) -> &'static str {
        match self {
            Self::FlowPulses => "Flow Pulses",
            Self::TransientTimes => "Transient",
            Self::PlaneSweep => "Plane Sweep",
            Self::IsoSweep => "Iso Sweep",
            Self::Turntable => "Turntable",
        }
    }
}

/// Playback clock and mode state for post-processing animations.
#[derive(Clone, Debug, PartialEq)]
pub struct AnimationState {
    pub playing: bool,
    pub mode: AnimationMode,
    pub looping: bool,
    pub speed: f32,
    pub phase: f32,
    pub time_s: f32,
    pub active_time_idx: usize,
}

/// Aggregated 3D visualization, animation, LUT modifier, and preset state.
#[derive(Clone, Debug)]
pub struct PostVizState {
    pub planes: [ExtraSlicePlane; 3],
    pub active_plane_idx: usize,
    pub iso: IsoSurfaceState,
    pub volume: VolumeRenderState,
    pub streamlines: StreamlineState,
    pub anim: AnimationState,
    pub presets: RepresentationPresetStore,
    pub active_look: PresentationLookPreset,
    pub log_scale: bool,
    pub reverse_lut: bool,
    pub volume_from_backend: bool,
    pub dirty_volume: bool,
    pub dirty_iso: bool,
    pub dirty_streamlines: bool,
    pub dirty_planes: bool,
}

impl PostVizState {
    /// Initializes 3D post-visualization state sized to the given SI bounding box.
    pub fn from_surface_bounds(aabb_min: [f64; 3], aabb_max: [f64; 3]) -> Self {
        let span_axis = crate::state::post_state::detect_dominant_axis(aabb_min, aabb_max);
        let hx = (aabb_max[0] - aabb_min[0]).abs();
        let hy = (aabb_max[1] - aabb_min[1]).abs();
        let y_mid = if span_axis == 1 && hy > 1.0e-6_f64 {
            (hy * (0.008_f64 / 0.14_f64)) as f32
        } else {
            0.0_f32
        };
        let x_off = if hx > 1.0e-6_f64 { (hx * 0.05_f64) as f32 } else { 0.0_f32 };
        let (p1_yaw, p1_pitch, p1_origin) = match span_axis {
            0 => (90.0_f32, 0.0_f32, [0.0_f32, 0.0_f32, 0.0_f32]),
            2 => (0.0_f32, 0.0_f32, [0.0_f32, 0.0_f32, 0.0_f32]),
            _ => (0.0_f32, 90.0_f32, [0.0_f32, y_mid, 0.0_f32]),
        };

        let mut p1 = ExtraSlicePlane {
            enabled: false,
            label: "P1 Span".into(),
            origin: p1_origin,
            normal: [0.0_f32, 1.0_f32, 0.0_f32],
            yaw_deg: p1_yaw,
            pitch_deg: p1_pitch,
            clip_surface: false,
            opacity: 0.85_f32,
            show_contours: true,
        };
        p1.update_normal_from_angles();

        let (p2_yaw, p2_pitch, p2_origin) = if span_axis == 2 {
            (90.0_f32, 0.0_f32, [0.0_f32, 0.0_f32, 0.0_f32])
        } else {
            (90.0_f32, 0.0_f32, [x_off, 0.0_f32, 0.0_f32])
        };
        let mut p2 = ExtraSlicePlane {
            enabled: false,
            label: "P2 Chord".into(),
            origin: p2_origin,
            normal: [1.0_f32, 0.0_f32, 0.0_f32],
            yaw_deg: p2_yaw,
            pitch_deg: p2_pitch,
            clip_surface: false,
            opacity: 0.78_f32,
            show_contours: true,
        };
        p2.update_normal_from_angles();

        let (p3_yaw, p3_pitch) = if span_axis == 2 {
            (0.0_f32, 90.0_f32)
        } else {
            (0.0_f32, 0.0_f32)
        };
        let mut p3 = ExtraSlicePlane {
            enabled: false,
            label: "P3 Pitch".into(),
            origin: [0.0_f32, 0.0_f32, 0.0_f32],
            normal: [0.0_f32, 0.0_f32, 1.0_f32],
            yaw_deg: p3_yaw,
            pitch_deg: p3_pitch,
            clip_surface: false,
            opacity: 0.72_f32,
            show_contours: true,
        };
        p3.update_normal_from_angles();

        let mut volume = VolumeRenderState {
            enabled: false,
            field: ScalarFieldId::Temperature,
            preset: VolumeTransferPreset::ThermalPlume,
            density_scale: 2.6_f32,
            threshold_low: 0.25_f32,
            threshold_high: 0.95_f32,
            gamma: 1.25_f32,
            step_count: 96,
            show_bounds_wire: false,
        };
        volume.apply_preset(VolumeTransferPreset::ThermalPlume);

        Self {
            planes: [p1, p2, p3],
            active_plane_idx: 0,
            iso: IsoSurfaceState {
                layers: [
                    IsoLayerSpec {
                        enabled: false,
                        field: ScalarFieldId::Temperature,
                        iso_value: 1320.0_f32,
                        color_by: None,
                        opacity: 0.45_f32,
                        lit_shading: true,
                        tint_rgb: [0.98_f32, 0.56_f32, 0.22_f32],
                    },
                    IsoLayerSpec {
                        enabled: false,
                        field: ScalarFieldId::QCriterion,
                        iso_value: 1.8e5_f32,
                        color_by: Some(ScalarFieldId::VelocityMag),
                        opacity: 0.62_f32,
                        lit_shading: true,
                        tint_rgb: [0.22_f32, 0.78_f32, 0.62_f32],
                    },
                    IsoLayerSpec {
                        enabled: false,
                        field: ScalarFieldId::Pressure,
                        iso_value: -15_000.0_f32,
                        color_by: None,
                        opacity: 0.38_f32,
                        lit_shading: true,
                        tint_rgb: [0.30_f32, 0.58_f32, 0.96_f32],
                    },
                ],
                show_wire: false,
            },
            volume,
            streamlines: StreamlineState {
                enabled: false,
                seed_mode: StreamlineSeedMode::InletRake,
                n_lines: 24,
                max_steps: 96,
                ribbon_width_factor: 1.0_f32,
                animate_pulses: true,
                pulse_speed: 1.0_f32,
                color_by_speed: true,
            },
            anim: AnimationState {
                playing: false,
                mode: AnimationMode::FlowPulses,
                looping: true,
                speed: 1.0_f32,
                phase: 0.0_f32,
                time_s: 0.0_f32,
                active_time_idx: 0,
            },
            presets: RepresentationPresetStore::default(),
            active_look: PresentationLookPreset::EngineeringUnlit,
            log_scale: false,
            reverse_lut: false,
            volume_from_backend: false,
            dirty_volume: true,
            dirty_iso: true,
            dirty_streamlines: true,
            dirty_planes: true,
        }
    }

    /// Marks every 3D visualization GPU buffer for rebuild.
    pub fn mark_all_dirty(&mut self) {
        self.dirty_volume = true;
        self.dirty_iso = true;
        self.dirty_streamlines = true;
        self.dirty_planes = true;
    }

    /// Returns `true` if any iso layer, volume, streamlines, or extra plane P2/P3 is active.
    pub fn any_3d_active(&self) -> bool {
        self.volume.enabled
            || self.streamlines.enabled
            || self.iso.layers.iter().any(|l| l.enabled)
            || self.planes[1].enabled
            || self.planes[2].enabled
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn from_surface_bounds_and_any_3d_active() {
        let mut viz = PostVizState::from_surface_bounds([-0.05, -0.07, -0.02], [0.05, 0.07, 0.02]);
        assert!(!viz.any_3d_active());
        assert!((viz.planes[0].normal[1] - 1.0_f32).abs() < 1.0e-5_f32);
        assert!((viz.planes[1].normal[0] - 1.0_f32).abs() < 1.0e-5_f32);
        assert!((viz.planes[2].normal[2] - 1.0_f32).abs() < 1.0e-5_f32);
        assert!((viz.planes[0].origin[1] - 0.008_f32).abs() < 1.0e-5_f32);

        viz.planes[0].enabled = true;
        assert!(!viz.any_3d_active());
        viz.planes[1].enabled = true;
        assert!(viz.any_3d_active());
        viz.planes[1].enabled = false;
        viz.iso.layers[2].enabled = true;
        assert!(viz.any_3d_active());
        viz.iso.layers[2].enabled = false;
        viz.streamlines.enabled = true;
        assert!(viz.any_3d_active());
        viz.streamlines.enabled = false;
        viz.volume.enabled = true;
        assert!(viz.any_3d_active());

        viz.dirty_volume = false;
        viz.dirty_iso = false;
        viz.dirty_streamlines = false;
        viz.dirty_planes = false;
        viz.mark_all_dirty();
        assert!(viz.dirty_volume && viz.dirty_iso && viz.dirty_streamlines && viz.dirty_planes);

        viz.planes[0].yaw_deg = 37.0_f32;
        viz.planes[0].pitch_deg = 22.0_f32;
        viz.planes[0].update_normal_from_angles();
        let n = viz.planes[0].normal;
        let len = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
        assert!((len - 1.0_f32).abs() < 1.0e-5_f32);
    }

    #[test]
    fn volume_apply_preset_and_ascii_labels() {
        let mut viz = PostVizState::from_surface_bounds([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
        viz.volume.apply_preset(VolumeTransferPreset::WakeCloud);
        assert_eq!(viz.volume.preset, VolumeTransferPreset::WakeCloud);
        assert_eq!(viz.volume.field, ScalarFieldId::VelocityMag);

        viz.volume.apply_preset(VolumeTransferPreset::VortexCore);
        assert_eq!(viz.volume.field, ScalarFieldId::QCriterion);
        assert!(viz.volume.threshold_low > 0.2_f32);

        viz.volume.apply_preset(VolumeTransferPreset::FullField);
        assert_eq!(viz.volume.field, ScalarFieldId::QCriterion);
        assert_eq!(viz.volume.threshold_low, 0.0_f32);
        assert_eq!(viz.volume.threshold_high, 1.0_f32);

        viz.volume.apply_preset(VolumeTransferPreset::ThermalPlume);
        assert_eq!(viz.volume.field, ScalarFieldId::Temperature);

        for p in VolumeTransferPreset::ALL {
            assert!(p.label().is_ascii());
        }
        for s in StreamlineSeedMode::ALL {
            assert!(s.label().is_ascii());
        }
        for m in AnimationMode::ALL {
            assert!(m.label().is_ascii());
        }
    }
}
