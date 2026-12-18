//! Parametric 3D actor gizmo state for farfield bounds, MRF rotating zones,
//! DPM spray cones, FW-H acoustic microphone arrays, and anisotropic porous
//! media zones. All distances are stored in SI metres (`m`).

use std::f64::consts::TAU;

use glam::{Mat3, Quat, Vec3};
use serde::{Deserialize, Serialize};

/// Lanczos approximation of the Gamma function Γ(z) (adapted from `CAEVisOpus55Max.txt`).
pub fn gamma_fn(z: f64) -> f64 {
    if z < 0.5_f64 {
        return std::f64::consts::PI / ((std::f64::consts::PI * z).sin() * gamma_fn(1.0_f64 - z));
    }
    const G: [f64; 8] = [
        676.520_368_121_885_1,
        -1_259.139_216_722_402_8,
        771.323_428_777_653_1,
        -176.615_029_162_140_6,
        12.507_343_278_686_905,
        -0.138_571_095_265_720_12,
        9.984_369_578_019_572e-6,
        1.505_632_735_149_311_6e-7,
    ];
    let z = z - 1.0_f64;
    let x = G
        .iter()
        .enumerate()
        .fold(0.999_999_999_999_809_9, |acc, (i, c)| acc + c / (z + i as f64 + 1.0_f64));
    let t = z + 7.5_f64;
    (2.0_f64 * std::f64::consts::PI).sqrt() * t.powf(z + 0.5_f64) * (-t).exp() * x
}

fn bessel_j(n: u32, x: f64) -> f64 {
    let mut term = (x * 0.5_f64).powi(n as i32) / gamma_fn(n as f64 + 1.0_f64);
    let mut s = term;
    for k in 1..40 {
        term *= -(x * x) / (4.0_f64 * k as f64 * (k + n) as f64);
        s += term;
        if term.abs() < 1.0e-16_f64 * s.abs() {
            break;
        }
    }
    s
}

fn snap_multiplier(value: f32, snap_quarter_l: bool) -> f32 {
    let clamped = value.max(0.0_f32);
    if snap_quarter_l {
        (clamped * 4.0_f32).round() * 0.25_f32
    } else {
        clamped
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct FarfieldGizmo {
    pub enabled: bool,
    pub upstream_l: f32,
    pub downstream_l: f32,
    pub lateral_l: f32,
    pub snap_quarter_l: bool,
}

impl FarfieldGizmo {
    /// Computes farfield `[min, max]` bounds in metres from geometry AABB
    /// using characteristic length `L = max(dx, dy, dz)`.
    pub fn bounds_m(&self, geom_min: [f64; 3], geom_max: [f64; 3]) -> ([f64; 3], [f64; 3]) {
        let dx = (geom_max[0] - geom_min[0]).max(0.0_f64);
        let dy = (geom_max[1] - geom_min[1]).max(0.0_f64);
        let dz = (geom_max[2] - geom_min[2]).max(0.0_f64);
        let char_l = dx.max(dy).max(dz).max(1.0e-9_f64);

        let up = (snap_multiplier(self.upstream_l, self.snap_quarter_l) as f64) * char_l;
        let down = (snap_multiplier(self.downstream_l, self.snap_quarter_l) as f64) * char_l;
        let lat = (snap_multiplier(self.lateral_l, self.snap_quarter_l) as f64) * char_l;

        (
            [geom_min[0] - up, geom_min[1] - lat, geom_min[2] - lat],
            [geom_max[0] + down, geom_max[1] + lat, geom_max[2] + lat],
        )
    }

    /// Computes wind-tunnel YZ-plane blockage ratio percentage.
    pub fn blockage_ratio_pct(&self, geom_min: [f64; 3], geom_max: [f64; 3]) -> f64 {
        let geom_dy = (geom_max[1] - geom_min[1]).max(0.0_f64);
        let geom_dz = (geom_max[2] - geom_min[2]).max(0.0_f64);
        let frontal_area_yz = geom_dy * geom_dz;

        let (dom_min, dom_max) = self.bounds_m(geom_min, geom_max);
        let dom_dy = (dom_max[1] - dom_min[1]).max(0.0_f64);
        let dom_dz = (dom_max[2] - dom_min[2]).max(0.0_f64);
        let domain_area_yz = dom_dy * dom_dz;

        if domain_area_yz > 0.0_f64 {
            (frontal_area_yz / domain_area_yz) * 100.0_f64
        } else {
            0.0_f64
        }
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct MrfZoneGizmo {
    pub enabled: bool,
    pub center: [f64; 3],
    pub radius_m: f64,
    pub height_m: f64,
    pub rpm: f64,
    pub n_blades: u32,
    pub speed_of_sound_ms: f64,
    pub v_inf_ms: f64,
}

impl MrfZoneGizmo {
    pub fn tip_speed_ms(&self) -> f64 {
        let omega = self.rpm * (TAU / 60.0_f64);
        omega * self.radius_m.max(0.0_f64)
    }

    pub fn tip_mach(&self) -> f64 {
        self.tip_speed_ms() / self.speed_of_sound_ms.max(1.0_f64)
    }

    pub fn helical_mach(&self) -> f64 {
        self.tip_speed_ms().hypot(self.v_inf_ms) / self.speed_of_sound_ms.max(1.0_f64)
    }

    pub fn bpf_hz(&self) -> f64 {
        (self.rpm / 60.0_f64) * (self.n_blades as f64)
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct DpmSprayGizmo {
    pub enabled: bool,
    pub origin: [f64; 3],
    pub direction: [f32; 3],
    pub half_angle_deg: f32,
    pub length_m: f32,
    pub d32_um: f64,
    pub spread_n: f64,
}

impl DpmSprayGizmo {
    /// Characteristic Rosin-Rammler diameter X̄ = d32 · Γ(1 − 1/n) [µm].
    pub fn x_bar_um(&self) -> f64 {
        let n = self.spread_n.max(1.2_f64);
        self.d32_um * gamma_fn(1.0_f64 - 1.0_f64 / n)
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct FwhMicGizmo {
    pub enabled: bool,
    pub center: [f64; 3],
    pub radius_m: f64,
    pub n_mics: u32,
}

impl FwhMicGizmo {
    /// Gutin far-field tonal + broadband OASPL estimate [dB re 20 µPa] (`CAEVisOpus55Max.txt`).
    pub fn gutin_oaspl_db(&self, mrf: &MrfZoneGizmo, theta_deg: f64) -> f64 {
        let a0 = mrf.speed_of_sound_ms.max(1.0_f64);
        let om = mrf.rpm / 60.0_f64 * TAU;
        let r_tip = mrf.radius_m.max(1.0e-4_f64);
        let re = 0.8_f64 * r_tip;
        let s = self.radius_m.max(0.05_f64);
        let th = theta_deg.to_radians();
        let thrust = 29.3_f64;
        let torque = 0.48_f64;
        let mut energy = 0.0_f64;
        if om > 1.0e-3_f64 {
            for m in 1..=3u32 {
                let mb = (m * mrf.n_blades.max(1)) as f64;
                let pm = mb * om / (2.0_f64 * 2.0_f64.sqrt() * std::f64::consts::PI * a0 * s)
                    * (-thrust * th.cos() + torque * a0 / (om * re * re)).abs()
                    * bessel_j(m * mrf.n_blades.max(1), mb * om * re * th.sin() / a0).abs();
                energy += (pm / 2.0e-5_f64).powi(2);
            }
        }
        let mt = (om * r_tip / a0).max(0.01_f64);
        let bb = 58.0_f64 + 50.0_f64 * (mt / 0.4_f64).log10() - 20.0_f64 * s.log10()
            + 10.0_f64 * (0.3_f64 + th.sin().powi(2)).log10();
        10.0_f64 * (energy + 10.0_f64.powf(bb / 10.0_f64)).log10()
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct PorousZoneGizmo {
    pub enabled: bool,
    pub center: [f64; 3],
    pub half_extents: [f32; 3],
    pub yaw_deg: f32,
    pub pitch_deg: f32,
    pub d_ratio: [f64; 3],
}

impl PorousZoneGizmo {
    /// Returns the orthonormal principal axes `[e1, e2, e3]` obtained by
    /// rotating world axes by yaw about `+Y` and then pitch about local `+Z`.
    pub fn principal_axes(&self) -> [Vec3; 3] {
        let rot = Quat::from_rotation_y(self.yaw_deg.to_radians())
            * Quat::from_rotation_z(self.pitch_deg.to_radians());
        [
            (rot * Vec3::X).normalize_or(Vec3::X),
            (rot * Vec3::Y).normalize_or(Vec3::Y),
            (rot * Vec3::Z).normalize_or(Vec3::Z),
        ]
    }

    /// Darcy viscous resistance tensor D = R · diag(1/K) · Rᵀ [m⁻²] scaled by base K = 1e-7 m².
    pub fn darcy_viscous_tensor(&self) -> Mat3 {
        let [e1, e2, e3] = self.principal_axes();
        let r = Mat3::from_cols(e1, e2, e3);
        let diag = Vec3::new(
            (self.d_ratio[0].max(1.0e-3_f64) * 1.0e7_f64) as f32,
            (self.d_ratio[1].max(1.0e-3_f64) * 1.0e7_f64) as f32,
            (self.d_ratio[2].max(1.0e-3_f64) * 1.0e7_f64) as f32,
        );
        r * Mat3::from_diagonal(diag) * r.transpose()
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ActorGizmoState {
    pub show_any: bool,
    pub farfield: FarfieldGizmo,
    pub mrf: MrfZoneGizmo,
    pub dpm: DpmSprayGizmo,
    pub fwh: FwhMicGizmo,
    pub porous: PorousZoneGizmo,
}

impl Default for ActorGizmoState {
    fn default() -> Self {
        Self {
            show_any: false,
            farfield: FarfieldGizmo {
                enabled: true,
                upstream_l: 1.5_f32,
                downstream_l: 2.5_f32,
                lateral_l: 1.2_f32,
                snap_quarter_l: true,
            },
            mrf: MrfZoneGizmo {
                enabled: true,
                center: [0.0_f64, 0.0_f64, 0.0_f64],
                radius_m: 0.045_f64,
                height_m: 0.16_f64,
                rpm: 12000.0_f64,
                n_blades: 36,
                speed_of_sound_ms: 560.0_f64,
                v_inf_ms: 45.0_f64,
            },
            dpm: DpmSprayGizmo {
                enabled: false,
                origin: [-0.04_f64, 0.0_f64, 0.0_f64],
                direction: [1.0_f32, 0.0_f32, 0.0_f32],
                half_angle_deg: 18.0_f32,
                length_m: 0.10_f32,
                d32_um: 35.0_f64,
                spread_n: 2.6_f64,
            },
            fwh: FwhMicGizmo {
                enabled: false,
                center: [0.0_f64, 0.0_f64, 0.0_f64],
                radius_m: 0.25_f64,
                n_mics: 12,
            },
            porous: PorousZoneGizmo {
                enabled: false,
                center: [0.06_f64, 0.0_f64, 0.0_f64],
                half_extents: [0.015_f32, 0.055_f32, 0.025_f32],
                yaw_deg: 0.0_f32,
                pitch_deg: 0.0_f32,
                d_ratio: [1.0_f64, 25.0_f64, 25.0_f64],
            },
        }
    }
}

impl ActorGizmoState {
    /// Recenters and scales all spatial gizmos proportionally to a geometry AABB.
    pub fn fit_to_aabb(&mut self, min: [f64; 3], max: [f64; 3]) {
        let center = [
            0.5_f64 * (min[0] + max[0]),
            0.5_f64 * (min[1] + max[1]),
            0.5_f64 * (min[2] + max[2]),
        ];
        let ext = [
            (max[0] - min[0]).max(0.0_f64),
            (max[1] - min[1]).max(0.0_f64),
            (max[2] - min[2]).max(0.0_f64),
        ];
        let char_l = ext[0].max(ext[1]).max(ext[2]).max(1.0e-9_f64);

        self.mrf.center = center;
        self.mrf.radius_m = (0.5_f64 * ext[0].hypot(ext[2]) * 1.15_f64).max(char_l * 0.30_f64);
        self.mrf.height_m = (ext[1] * 1.15_f64).max(char_l * 0.50_f64);

        self.dpm.origin = [min[0] - 0.25_f64 * char_l, center[1], center[2]];
        self.dpm.length_m = (0.75_f64 * char_l) as f32;

        self.fwh.center = center;
        self.fwh.radius_m = 1.8_f64 * char_l;

        self.porous.center = [max[0] + 0.18_f64 * char_l, center[1], center[2]];
        self.porous.half_extents = [
            (0.12_f64 * char_l) as f32,
            (0.40_f64 * ext[1].max(char_l * 0.20_f64)) as f32,
            (0.45_f64 * ext[2].max(char_l * 0.20_f64)) as f32,
        ];
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn farfield_blockage_ratio_and_mrf_tip_mach_math() {
        let mut gizmos = ActorGizmoState::default();
        let geom_min = [-0.024_f64, -0.070_f64, -0.010_f64];
        let geom_max = [0.036_f64, 0.070_f64, 0.010_f64]; // L = 0.14 m

        // lateral_l = 1.2 snaps to 1.25 when snap_quarter_l is enabled
        let (dmin, dmax) = gizmos.farfield.bounds_m(geom_min, geom_max);
        assert!((dmin[0] - (-0.024_f64 - 1.5_f64 * 0.14_f64)).abs() < 1.0e-12_f64);
        assert!((dmax[0] - (0.036_f64 + 2.5_f64 * 0.14_f64)).abs() < 1.0e-12_f64);
        assert!((dmin[1] - (-0.070_f64 - 1.25_f64 * 0.14_f64)).abs() < 1.0e-12_f64);
        assert!((dmax[2] - (0.010_f64 + 1.25_f64 * 0.14_f64)).abs() < 1.0e-12_f64);

        let expected_frontal = 0.14_f64 * 0.02_f64;
        let expected_domain = (0.14_f64 + 2.5_f64 * 0.14_f64) * (0.02_f64 + 2.5_f64 * 0.14_f64);
        let expected_pct = (expected_frontal / expected_domain) * 100.0_f64;
        assert!((gizmos.farfield.blockage_ratio_pct(geom_min, geom_max) - expected_pct).abs() < 1.0e-9_f64);

        // Unsnapped lateral_l = 1.2 produces slightly higher blockage
        let snapped_pct = gizmos.farfield.blockage_ratio_pct(geom_min, geom_max);
        gizmos.farfield.snap_quarter_l = false;
        assert!(gizmos.farfield.blockage_ratio_pct(geom_min, geom_max) > snapped_pct);

        // MRF kinematics: 12000 rpm, r = 0.045 m, a = 560 m/s, 36 blades
        let expected_tip_speed = 12000.0_f64 * (TAU / 60.0_f64) * 0.045_f64;
        assert!((gizmos.mrf.tip_speed_ms() - expected_tip_speed).abs() < 1.0e-9_f64);
        assert!((gizmos.mrf.tip_mach() - expected_tip_speed / 560.0_f64).abs() < 1.0e-9_f64);
        assert!(gizmos.mrf.helical_mach() > gizmos.mrf.tip_mach());
        assert!((gizmos.mrf.bpf_hz() - 7200.0_f64).abs() < 1.0e-9_f64);

        // Rosin-Rammler X_bar and Gutin OASPL sanity
        let x_bar = gizmos.dpm.x_bar_um();
        assert!(x_bar.is_finite() && x_bar > gizmos.dpm.d32_um);
        let oaspl = gizmos.fwh.gutin_oaspl_db(&gizmos.mrf, 90.0_f64);
        assert!(oaspl.is_finite() && oaspl > 30.0_f64 && oaspl < 180.0_f64);

        // Porous principal axes remain orthonormal and right-handed + symmetric Darcy tensor
        gizmos.porous.yaw_deg = 32.0_f32;
        gizmos.porous.pitch_deg = -14.0_f32;
        let [e1, e2, e3] = gizmos.porous.principal_axes();
        assert!((e1.length() - 1.0_f32).abs() < 1.0e-5_f32);
        assert!(e1.dot(e2).abs() < 1.0e-5_f32);
        assert!((e1.cross(e2).dot(e3) - 1.0_f32).abs() < 1.0e-5_f32);
        let dt = gizmos.porous.darcy_viscous_tensor();
        assert!((dt.x_axis.y - dt.y_axis.x).abs() < 1.0e-1_f32);
        assert!((dt.x_axis.z - dt.z_axis.x).abs() < 1.0e-1_f32);

        // fit_to_aabb scales cleanly down to micro-scale geometry (60 um)
        gizmos.fit_to_aabb([0.0_f64, 0.0_f64, 0.0_f64], [20.0e-6_f64, 60.0e-6_f64, 15.0e-6_f64]);
        assert!((gizmos.fwh.radius_m - 1.8_f64 * 60.0e-6_f64).abs() < 1.0e-12_f64);
        assert!(gizmos.mrf.radius_m > 0.0_f64 && gizmos.mrf.height_m > 60.0e-6_f64);
    }
}
