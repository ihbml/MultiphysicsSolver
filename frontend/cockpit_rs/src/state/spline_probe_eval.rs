//! Analytic boundary-layer evaluation helpers, Spalding wall law, and finite differences
//! shared by `spline_probe.rs`.

use std::f64::consts::PI;

pub(crate) fn solve_spalding_uplus(yplus: f64, kappa: f64, b_const: f64) -> f64 {
    if yplus <= 0.0_f64 {
        return 0.0_f64;
    }
    let exp_neg_kb = (-kappa * b_const).exp();
    let mut u = if yplus < 11.0_f64 {
        yplus
    } else {
        (yplus.ln() / kappa + b_const).max(1.0_f64)
    };
    for _ in 0..14 {
        let ku = (kappa * u).min(45.0_f64);
        let ek = ku.exp();
        let dpoly = 1.0_f64 + ku + 0.5_f64 * ku * ku;
        let f = u + exp_neg_kb * (ek - (dpoly + (ku * ku * ku) / 6.0_f64)) - yplus;
        let df = 1.0_f64 + kappa * exp_neg_kb * (ek - dpoly);
        let step = f / df.max(1.0e-6_f64);
        u = (u - step).clamp(0.0_f64, yplus.max(35.0_f64));
        if step.abs() < 1.0e-11_f64 {
            break;
        }
    }
    u
}

/// Analytic turbine blade surface temperature (`K`) consistent with `post_state.rs`.
pub(crate) fn analytic_wall_temp(u: f64, v: f64, w: f64) -> f64 {
    let span_p = 0.72_f64 + 0.28_f64 * (PI * v).sin();
    (1073.0_f64
        + 340.0_f64 * (0.15_f64 + 0.85_f64 * (-3.2_f64 * u).exp()) * span_p
        + 4.8_f64 * (w - 0.5_f64))
        .clamp(1073.0_f64, 1413.0_f64)
}

/// Analytic 3D boundary-layer temperature (`K`) at normal distance `n_dist` from the wall.
pub(crate) fn analytic_bl_temp(u: f64, v: f64, w: f64, n_dist: f64, diag: f64, t_ref_k: f64) -> f64 {
    let t_wall = analytic_wall_temp(u, v, w);
    let delta_t = (diag * (0.024_f64 + 0.056_f64 * u.sqrt())).max(1.0e-4_f64);
    t_ref_k + (t_wall - t_ref_k) * (-n_dist.max(0.0_f64) / delta_t).exp()
}

pub(crate) fn analytic_pressure_and_cp(u: f64, v: f64, w: f64) -> (f64, f64) {
    let stag = 32_000.0_f64 * (-10.0_f64 * u).exp();
    let suction = -42_000.0_f64
        * (1.0_f64 - (-12.0_f64 * u).exp())
        * (-((u - 0.34_f64) / 0.24_f64).powi(2)).exp()
        * (0.55_f64 + 0.45_f64 * w);
    let p_pa = stag + suction + 6_000.0_f64 * u * (0.8_f64 + 0.2_f64 * (PI * v).sin());

    let base = (-11.0_f64 * u).exp() + 0.18_f64 * u.powf(0.9_f64);
    let trough = 1.35_f64
        * (1.0_f64 - (-14.0_f64 * u).exp())
        * (-((u - 0.35_f64) / 0.22_f64).powi(2)).exp()
        * (0.65_f64 + 0.35_f64 * w);
    (p_pa, base - trough)
}

pub(crate) fn analytic_u_inf(u: f64, v: f64, w: f64) -> f64 {
    let accel = 265.0_f64
        * (1.0_f64 - (-6.0_f64 * u).exp())
        * (-((u - 0.38_f64) / 0.42_f64).powi(2)).exp();
    (18.0_f64 + accel * (1.0_f64 + 0.14_f64 * v) + 24.0_f64 * w).clamp(12.0_f64, 340.0_f64)
}

pub(crate) fn analytic_tau_w(u: f64, v: f64) -> f64 {
    (48.0_f64 + 95.0_f64 * (-4.5_f64 * u).exp()) * (0.8_f64 + 0.2_f64 * (PI * v).sin())
}

pub(crate) fn central_or_onesided_diff(s: &[f64], f: impl Fn(usize) -> f64, i: usize) -> f64 {
    let n = s.len();
    if n < 2 {
        return 0.0_f64;
    }
    if i == 0 {
        (f(1) - f(0)) / (s[1] - s[0]).max(1.0e-12_f64)
    } else if i + 1 == n {
        (f(n - 1) - f(n - 2)) / (s[n - 1] - s[n - 2]).max(1.0e-12_f64)
    } else {
        (f(i + 1) - f(i - 1)) / (s[i + 1] - s[i - 1]).max(1.0e-12_f64)
    }
}

#[cfg(test)]
mod tests {
    use glam::DVec3;

    use crate::io::build_demo_turbine_blade;
    use crate::render::raycast::project_point_to_surface;
    use crate::state::spline_probe::{
        catmull_rom_segment, eval_centripetal_catmull_rom, resolve_patch_name, ProbeKind,
        ProbePickMode, SplineProbeStore,
    };

    #[test]
    fn catmull_rom_interpolates_endpoints() {
        let pts = vec![
            DVec3::new(0.0, 0.0, 0.0),
            DVec3::new(0.2, 0.15, 0.0),
            DVec3::new(0.55, -0.05, 0.1),
            DVec3::new(1.0, 0.0, 0.0),
        ];
        let curve = eval_centripetal_catmull_rom(&pts, 41);
        assert_eq!(curve.len(), 41);
        assert!((curve[0].0 - pts[0]).length() < 1.0e-12);
        assert!((curve[40].0 - pts[3]).length() < 1.0e-12);
        assert!(curve[40].1 > 1.0);
        for w in curve.windows(2) {
            assert!(w[1].1 >= w[0].1);
        }
        let seg_mid = catmull_rom_segment(pts[0], pts[1], pts[2], pts[3], 0.0);
        let seg_end = catmull_rom_segment(pts[0], pts[1], pts[2], pts[3], 1.0);
        assert!((seg_mid - pts[1]).length() < 1.0e-12);
        assert!((seg_end - pts[2]).length() < 1.0e-12);
    }

    #[test]
    fn wall_probe_kpis_and_trapezoidal_integral_consistent() {
        let surf = build_demo_turbine_blade();
        let store = SplineProbeStore::from_surface(&surf);
        assert_eq!(store.probes.len(), 2);
        let probe = store.active().expect("default chord spline");
        assert!(probe.samples.len() >= 12);
        assert!(probe.kpis.total_length_m > 0.02);
        assert!(probe.kpis.t_min_k >= 1072.0 && probe.kpis.t_max_k <= 1414.0);
        assert!(probe.kpis.q_w_max_w_m2 > 0.0);

        let mut manual_int = 0.0_f64;
        for w in probe.samples.windows(2) {
            let ds = w[1].s_m - w[0].s_m;
            assert!(ds >= 0.0);
            manual_int += 0.5_f64 * (w[0].q_w_w_m2 + w[1].q_w_w_m2) * ds;
        }
        assert!((manual_int - probe.kpis.q_line_integral_w_m).abs() < 1.0e-10);
    }

    #[test]
    fn bl_normal_rake_generates_monotone_s_m() {
        let surf = build_demo_turbine_blade();
        let mut store = SplineProbeStore::from_surface(&surf);
        let seed = [surf.aabb_min[0], 0.0, 0.0];
        let hit = project_point_to_surface(seed, &surf, None).expect("surface hit");
        let patch_name = resolve_patch_name(&surf, hit.patch_id);

        store.start_new_probe(ProbeKind::BoundaryLayerNormalRake, ProbePickMode::PickBlNormalPoint);
        store.apply_surface_hit(&hit, patch_name, &surf, None);

        let rake = store.active().expect("active rake");
        assert_eq!(store.pick_mode, ProbePickMode::None);
        assert_eq!(rake.samples.len(), 32);
        assert!((rake.samples[0].s_m).abs() < 1.0e-12);
        assert!((rake.samples[0].u_mag_ms).abs() < 1.0e-12);
        for w in rake.samples.windows(2) {
            assert!(w[1].s_m > w[0].s_m, "rake s_m must be strictly increasing");
            assert!(w[1].y_plus >= w[0].y_plus);
        }
        assert!(rake.samples[1].s_m - rake.samples[0].s_m < rake.samples[31].s_m - rake.samples[30].s_m);
    }
}
