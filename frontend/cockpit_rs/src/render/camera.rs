//! Double-precision (`f64`) orbit camera with infinite Reverse-Z projection and
//! camera-relative `f64 -> f32` coordinate shifting for jitter-free extreme zoom (5m -> 1µm).

use glam::{DVec3, Mat4, Vec2, Vec3, Vec4};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CameraPreset {
    Front,
    Back,
    Top,
    Bottom,
    Left,
    Right,
    Iso,
}

#[derive(Debug, Clone, Copy)]
pub struct CameraState {
    pub target: DVec3,
    pub azimuth: f64,
    pub elevation: f64,
    pub distance: f64,
    pub fov_y: f32,
    pub near: f32,
}

impl Default for CameraState {
    fn default() -> Self {
        Self {
            target: DVec3::ZERO,
            azimuth: 0.65,
            elevation: 0.38,
            distance: 0.28,
            fov_y: 35.0_f32.to_radians(),
            near: 1e-4,
        }
    }
}

/// Infinite Reverse-Z projection for WebGPU/wgpu NDC z in [0, 1].
/// Near plane maps to z = 1.0, infinity maps to z = 0.0 (`CompareFunction::GreaterEqual`).
pub fn reverse_z_infinite_projection(vertical_fov: f32, aspect: f32, near: f32) -> Mat4 {
    let f = 1.0 / (vertical_fov * 0.5).tan();
    let a = aspect.max(0.01);
    Mat4::from_cols(
        Vec4::new(f / a, 0.0, 0.0, 0.0),
        Vec4::new(0.0, f, 0.0, 0.0),
        Vec4::new(0.0, 0.0, 0.0, -1.0),
        Vec4::new(0.0, 0.0, near, 0.0),
    )
}

/// Subtracts the double-precision camera/scene origin in `f64` before casting to `f32`.
#[inline]
pub fn camera_relative_f32(world: DVec3, origin: DVec3) -> [f32; 3] {
    let d = world - origin;
    [d.x as f32, d.y as f32, d.z as f32]
}

impl CameraState {
    pub fn eye_world(&self) -> DVec3 {
        let ce = self.elevation.cos();
        self.target
            + DVec3::new(
                self.distance * ce * self.azimuth.sin(),
                self.distance * self.elevation.sin(),
                self.distance * ce * self.azimuth.cos(),
            )
    }

    /// Eye position relative to `origin` (which is typically `self.target` or scene center).
    pub fn eye_relative(&self, origin: DVec3) -> Vec3 {
        Vec3::from(camera_relative_f32(self.eye_world(), origin))
    }

    pub fn view_matrix_relative(&self, origin: DVec3) -> Mat4 {
        let eye = self.eye_relative(origin);
        let tgt = Vec3::from(camera_relative_f32(self.target, origin));
        Mat4::look_at_rh(eye, tgt, Vec3::Y)
    }

    pub fn dynamic_near(&self) -> f32 {
        ((self.distance * 1e-4) as f32).clamp(1e-7, 0.5)
    }

    pub fn view_proj_relative(&self, aspect: f32, origin: DVec3) -> (Mat4, Mat4, Mat4) {
        let view = self.view_matrix_relative(origin);
        let proj = reverse_z_infinite_projection(self.fov_y, aspect, self.dynamic_near());
        let vp = proj * view;
        (view, vp, vp.inverse())
    }

    pub fn orbit(&mut self, delta_px: Vec2) {
        self.azimuth -= (delta_px.x as f64) * 0.007;
        self.elevation = (self.elevation + (delta_px.y as f64) * 0.007).clamp(-1.52, 1.52);
    }

    pub fn pan(&mut self, delta_px: Vec2) {
        let ce = self.elevation.cos();
        let forward = DVec3::new(
            -ce * self.azimuth.sin(),
            -self.elevation.sin(),
            -ce * self.azimuth.cos(),
        )
        .normalize();
        let right = forward.cross(DVec3::Y).normalize_or_zero();
        let up = right.cross(forward).normalize_or_zero();
        let scale = self.distance * 0.0014;
        self.target += (-right * (delta_px.x as f64) + up * (delta_px.y as f64)) * scale;
    }

    pub fn dolly(&mut self, scroll_delta: f32) {
        let factor = (-scroll_delta as f64 * 0.0015).exp();
        self.distance = (self.distance * factor).clamp(1e-6, 1e4);
    }

    pub fn apply_preset(&mut self, preset: CameraPreset) {
        match preset {
            CameraPreset::Front => {
                self.azimuth = 0.0;
                self.elevation = 0.0;
            }
            CameraPreset::Back => {
                self.azimuth = std::f64::consts::PI;
                self.elevation = 0.0;
            }
            CameraPreset::Top => {
                self.azimuth = 0.0;
                self.elevation = 1.52;
            }
            CameraPreset::Bottom => {
                self.azimuth = 0.0;
                self.elevation = -1.52;
            }
            CameraPreset::Left => {
                self.azimuth = -std::f64::consts::FRAC_PI_2;
                self.elevation = 0.0;
            }
            CameraPreset::Right => {
                self.azimuth = std::f64::consts::FRAC_PI_2;
                self.elevation = 0.0;
            }
            CameraPreset::Iso => {
                self.azimuth = 0.65;
                self.elevation = 0.38;
            }
        }
    }

    pub fn fit_aabb(&mut self, min: [f64; 3], max: [f64; 3]) {
        let lo = DVec3::from(min);
        let hi = DVec3::from(max);
        self.target = (lo + hi) * 0.5;
        let radius = ((hi - lo).length() * 0.5).max(1e-4);
        self.distance = (radius / ((self.fov_y as f64 * 0.5).sin())).max(radius * 2.2);
    }

    pub fn jump_to_scale(&mut self, scale_m: f64) {
        self.distance = (scale_m * 1.6).clamp(1e-6, 1e4);
    }

    /// Formats the current camera distance as a human-readable engineering scale string.
    pub fn scale_label(&self) -> String {
        let d = self.distance;
        if d >= 1.0 {
            format!("{d:.2} m")
        } else if d >= 1e-3 {
            format!("{:.1} mm", d * 1e3)
        } else {
            format!("{:.1} µm", d * 1e6)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reverse_z_and_camera_relative_f64_precision() {
        let proj = reverse_z_infinite_projection(45.0_f32.to_radians(), 16.0 / 9.0, 0.01);
        // Point on the near plane (z = -0.01 in RH view space) must map to NDC z = 1.0.
        let p_near = proj * Vec4::new(0.0, 0.0, -0.01, 1.0);
        let z_near = p_near.z / p_near.w;
        assert!((z_near - 1.0).abs() < 1e-6, "near z = {z_near}");

        // Distant point (z = -10000) maps close to 0.0 (and strictly < z_near).
        let p_far = proj * Vec4::new(0.0, 0.0, -10_000.0, 1.0);
        let z_far = p_far.z / p_far.w;
        assert!(z_far > 0.0 && z_far < 1e-5, "far z = {z_far}");

        // Camera-relative f64 -> f32 preserves 1 µm precision even at 1,000,000 m offset!
        let origin = DVec3::new(1_000_000.0, 0.0, 0.0);
        let p1 = DVec3::new(1_000_000.000_001, 0.0, 0.0);
        let rel = camera_relative_f32(p1, origin);
        assert!((rel[0] - 1e-6).abs() < 1e-9, "rel.x = {}", rel[0]);
    }
}
