//! Multi-run comparison state, Pareto KPI ledger, and `ΔT = T_B - T_A` surface delta field.
//!
//! Coordinates `norm_pt` on `[0, 1]^3` map to the turbine blade frame:
//! `u` = chordwise (0 LE → 1 TE), `v` = spanwise (0 root → 1 tip), `w` = pitchwise (suction/pressure).

use std::f64::consts::PI;
use std::path::PathBuf;

use crate::io::SurfaceRenderData;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CompareMode {
    Wipe,
    Split,
    DeltaOnly,
}

impl CompareMode {
    pub const ALL: [Self; 3] = [Self::Wipe, Self::Split, Self::DeltaOnly];

    pub fn label(self) -> &'static str {
        match self {
            Self::Wipe => "Wipe",
            Self::Split => "Split",
            Self::DeltaOnly => "Δ Only",
        }
    }
}

#[derive(Clone, Debug)]
pub struct RunKpi {
    pub name: String,
    pub cd_counts: f64,
    pub dp0_loss_pct: f64,
    pub tmax_k: f64,
    pub eta_pct: f64,
    pub pareto_optimal: bool,
}

#[derive(Clone, Debug)]
pub struct CompareState {
    pub mode: CompareMode,
    pub wipe_pos: f32,
    pub show_surface_lic: bool,
    pub delta_max_k: f32,
    pub runs: Vec<RunKpi>,
    pub run_a_idx: usize,
    pub run_b_idx: usize,
    pub pie_menu_open: bool,
    pub pie_center: [f32; 2],
    pub delta_vert_scalars: Vec<f32>,
    pub delta_cell_scalars: Vec<f32>,
    pub run_a_case: Option<PathBuf>,
    pub run_b_case: Option<PathBuf>,
    pub run_a_time: String,
    pub run_b_time: String,
    pub compare_field_name: String,
    pub diff_mapping_mode: Option<String>,
    pub real_diff_active: bool,
}

impl CompareState {
    /// Seeds the 14-run Pareto design ledger and computes a smooth `ΔT = T_B - T_A` field.
    pub fn from_surface(surf: &SurfaceRenderData) -> Self {
        let mut state = Self {
            mode: CompareMode::Wipe,
            wipe_pos: 0.50_f32,
            show_surface_lic: true,
            delta_max_k: 60.0_f32,
            runs: seed_design_runs(),
            run_a_idx: 0,
            run_b_idx: 1,
            pie_menu_open: false,
            pie_center: [0.0_f32, 0.0_f32],
            delta_vert_scalars: Vec::new(),
            delta_cell_scalars: Vec::new(),
            run_a_case: None,
            run_b_case: None,
            run_a_time: "1".into(),
            run_b_time: "1".into(),
            compare_field_name: "T".into(),
            diff_mapping_mode: None,
            real_diff_active: false,
        };
        state.rebuild_delta_buffers(surf);
        state
    }

    /// Recomputes per-vertex and per-triangle `ΔT = T_B - T_A` values in `[-58.0, +58.0]` K.
    pub fn rebuild_delta_buffers(&mut self, surf: &SurfaceRenderData) {
        let n_verts = surf.positions_f64.len();
        let n_tris = surf.tri_group_id.len();
        self.delta_vert_scalars = Vec::with_capacity(n_verts);
        self.delta_cell_scalars = Vec::with_capacity(n_tris);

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

        for &pos in &surf.positions_f64 {
            let (u, v, w) = norm_pt(pos);
            self.delta_vert_scalars.push(eval_delta_t(u, v, w));
        }

        let mid = [
            0.5_f64 * (surf.aabb_min[0] + surf.aabb_max[0]),
            0.5_f64 * (surf.aabb_min[1] + surf.aabb_max[1]),
            0.5_f64 * (surf.aabb_min[2] + surf.aabb_max[2]),
        ];
        for t in 0..n_tris {
            let c = tri_centroid(surf, t * 3).unwrap_or(mid);
            let (u, v, w) = norm_pt(c);
            self.delta_cell_scalars.push(eval_delta_t(u, v, w));
        }
    }

    /// Returns `(ΔCd [cts], ΔΔp0_loss [%], ΔT_max [K], Δeta [%])` as `Run B - Run A`.
    pub fn kpi_deltas(&self) -> (f64, f64, f64, f64) {
        let (Some(a), Some(b)) = (self.runs.get(self.run_a_idx), self.runs.get(self.run_b_idx))
        else {
            return (0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);
        };
        (
            b.cd_counts - a.cd_counts,
            b.dp0_loss_pct - a.dp0_loss_pct,
            b.tmax_k - a.tmax_k,
            b.eta_pct - a.eta_pct,
        )
    }

    pub fn run_a(&self) -> Option<&RunKpi> {
        self.runs.get(self.run_a_idx)
    }

    pub fn run_b(&self) -> Option<&RunKpi> {
        self.runs.get(self.run_b_idx)
    }

    pub fn pareto_count(&self) -> usize {
        self.runs.iter().filter(|r| r.pareto_optimal).count()
    }

    /// Maps backend cell deltas onto surface triangles/vertices and locks symmetric `delta_max_k`.
    pub fn apply_real_delta_scalars(
        &mut self,
        surf: &SurfaceRenderData,
        cell_deltas: &[f32],
        mapping_mode: &str,
    ) {
        let n_tris = surf.indices.len() / 3;
        let n_verts = surf.positions_f64.len();
        if cell_deltas.is_empty() || n_tris == 0 {
            return;
        }

        let use_cell_ids = surf.tri_cell_id.len() == n_tris
            && (n_tris <= 1 || surf.tri_cell_id.iter().any(|&cid| cid != 0))
            && surf
                .tri_cell_id
                .iter()
                .all(|&cid| (cid as usize) < cell_deltas.len());

        self.delta_cell_scalars.clear();
        self.delta_cell_scalars.reserve(n_tris);
        for t in 0..n_tris {
            let val = if use_cell_ids {
                cell_deltas[surf.tri_cell_id[t] as usize]
            } else if cell_deltas.len() == n_tris {
                cell_deltas[t]
            } else if cell_deltas.len() == 1 {
                cell_deltas[0]
            } else {
                cell_deltas[t % cell_deltas.len()]
            };
            self.delta_cell_scalars.push(val);
        }

        let mut sums = vec![0.0_f64; n_verts];
        let mut counts = vec![0u32; n_verts];
        let (mut lo, mut hi) = (f32::INFINITY, f32::NEG_INFINITY);
        for (t, &val) in self.delta_cell_scalars.iter().enumerate() {
            if !val.is_finite() {
                continue;
            }
            lo = lo.min(val);
            hi = hi.max(val);
            let base = t * 3;
            for corner in 0..3 {
                let vi = surf.indices[base + corner] as usize;
                if let (Some(sum), Some(cnt)) = (sums.get_mut(vi), counts.get_mut(vi)) {
                    *sum += f64::from(val);
                    *cnt += 1;
                }
            }
        }

        self.delta_vert_scalars.clear();
        self.delta_vert_scalars.reserve(n_verts);
        for i in 0..n_verts {
            let v = if counts[i] > 0 {
                (sums[i] / f64::from(counts[i])) as f32
            } else {
                0.0_f32
            };
            self.delta_vert_scalars.push(v);
        }

        let lim = if lo.is_finite() && hi.is_finite() {
            lo.abs().max(hi.abs()).max(1.0e-3_f32)
        } else {
            1.0e-3_f32
        };
        self.delta_max_k = lim;
        self.real_diff_active = true;
        self.diff_mapping_mode = Some(mapping_mode.into());
    }

    /// Updates either Run A or Run B KPI metadata from a backend evaluation and refreshes Pareto flags.
    pub fn update_run_kpi_from_backend(
        &mut self,
        slot_b: bool,
        name: String,
        cd_counts: f64,
        dp0_loss_pct: f64,
        tmax_k: f64,
    ) {
        let idx = if slot_b { self.run_b_idx } else { self.run_a_idx };
        if let Some(run) = self.runs.get_mut(idx) {
            run.name = name;
            run.cd_counts = cd_counts;
            run.dp0_loss_pct = dp0_loss_pct;
            run.tmax_k = tmax_k;
        }
        recompute_pareto_flags(&mut self.runs);
    }

    /// Upserts an optimization candidate point on `(cd_counts, dp0_loss_pct)` and refreshes Pareto flags.
    pub fn push_opt_pareto_point(&mut self, label: String, obj1: f64, obj2: f64) {
        if let Some(existing) = self.runs.iter_mut().find(|r| r.name == label) {
            existing.cd_counts = obj1;
            existing.dp0_loss_pct = obj2;
        } else {
            self.runs.push(RunKpi {
                name: label,
                cd_counts: obj1,
                dp0_loss_pct: obj2,
                tmax_k: 0.0_f64,
                eta_pct: 0.0_f64,
                pareto_optimal: false,
            });
        }
        recompute_pareto_flags(&mut self.runs);
    }
}

fn recompute_pareto_flags(runs: &mut [RunKpi]) {
    let coords: Vec<(f64, f64)> = runs.iter().map(|r| (r.cd_counts, r.dp0_loss_pct)).collect();
    for (i, r) in runs.iter_mut().enumerate() {
        let dominated = coords.iter().enumerate().any(|(j, &(cd, dp))| {
            j != i
                && cd <= r.cd_counts
                && dp <= r.dp0_loss_pct
                && (cd < r.cd_counts || dp < r.dp0_loss_pct)
        });
        r.pareto_optimal = !dominated;
    }
}

fn seed_design_runs() -> Vec<RunKpi> {
    vec![
        RunKpi {
            name: "Run A: Baseline".to_string(),
            cd_counts: 148.2_f64,
            dp0_loss_pct: 3.84_f64,
            tmax_k: 1413.0_f64,
            eta_pct: 87.40_f64,
            pareto_optimal: false,
        },
        RunKpi {
            name: "Run B: Adjoint Opt".to_string(),
            cd_counts: 135.4_f64,
            dp0_loss_pct: 3.33_f64,
            tmax_k: 1359.0_f64,
            eta_pct: 89.65_f64,
            pareto_optimal: true,
        },
        RunKpi {
            name: "Opt-03: Thin TE".to_string(),
            cd_counts: 131.6_f64,
            dp0_loss_pct: 3.56_f64,
            tmax_k: 1378.0_f64,
            eta_pct: 89.12_f64,
            pareto_optimal: true,
        },
        RunKpi {
            name: "Opt-04: High Aft-Load".to_string(),
            cd_counts: 133.2_f64,
            dp0_loss_pct: 3.43_f64,
            tmax_k: 1368.0_f64,
            eta_pct: 89.42_f64,
            pareto_optimal: true,
        },
        RunKpi {
            name: "Opt-05: Bowed Stack".to_string(),
            cd_counts: 138.8_f64,
            dp0_loss_pct: 3.21_f64,
            tmax_k: 1351.0_f64,
            eta_pct: 89.78_f64,
            pareto_optimal: true,
        },
        RunKpi {
            name: "Opt-06: Lean Midspan".to_string(),
            cd_counts: 143.5_f64,
            dp0_loss_pct: 3.12_f64,
            tmax_k: 1344.0_f64,
            eta_pct: 89.54_f64,
            pareto_optimal: true,
        },
        RunKpi {
            name: "Opt-07: Film Shield".to_string(),
            cd_counts: 149.6_f64,
            dp0_loss_pct: 3.06_f64,
            tmax_k: 1338.0_f64,
            eta_pct: 89.18_f64,
            pareto_optimal: true,
        },
        RunKpi {
            name: "Opt-08: High-Lift LE".to_string(),
            cd_counts: 130.0_f64,
            dp0_loss_pct: 3.74_f64,
            tmax_k: 1384.0_f64,
            eta_pct: 88.85_f64,
            pareto_optimal: true,
        },
        RunKpi {
            name: "Cand-09: Pitch +4%".to_string(),
            cd_counts: 142.8_f64,
            dp0_loss_pct: 3.71_f64,
            tmax_k: 1399.0_f64,
            eta_pct: 87.75_f64,
            pareto_optimal: false,
        },
        RunKpi {
            name: "Cand-10: Camber -2°".to_string(),
            cd_counts: 146.1_f64,
            dp0_loss_pct: 3.58_f64,
            tmax_k: 1392.0_f64,
            eta_pct: 88.05_f64,
            pareto_optimal: false,
        },
        RunKpi {
            name: "Cand-11: Coarse Tip".to_string(),
            cd_counts: 151.3_f64,
            dp0_loss_pct: 3.96_f64,
            tmax_k: 1421.0_f64,
            eta_pct: 86.85_f64,
            pareto_optimal: false,
        },
        RunKpi {
            name: "Cand-12: Stagger +1°".to_string(),
            cd_counts: 137.5_f64,
            dp0_loss_pct: 3.49_f64,
            tmax_k: 1374.0_f64,
            eta_pct: 88.90_f64,
            pareto_optimal: false,
        },
        RunKpi {
            name: "Cand-13: Slot Bias".to_string(),
            cd_counts: 144.9_f64,
            dp0_loss_pct: 3.39_f64,
            tmax_k: 1378.0_f64,
            eta_pct: 88.62_f64,
            pareto_optimal: false,
        },
        RunKpi {
            name: "Cand-14: Wide Fillet".to_string(),
            cd_counts: 153.8_f64,
            dp0_loss_pct: 3.44_f64,
            tmax_k: 1396.0_f64,
            eta_pct: 87.92_f64,
            pareto_optimal: false,
        },
    ]
}

/// Evaluates a smooth `ΔT = T_B - T_A` field clamped strictly to `[-58.0, +58.0]` K.
/// Mid-chord / suction regions cool strongly while localized tip/root junctions warm up.
fn eval_delta_t(u: f64, v: f64, w: f64) -> f32 {
    let mid_suction = ((u - 0.42_f64) / 0.26_f64).powi(2) + ((v - 0.52_f64) / 0.30_f64).powi(2);
    let cool_mid = -55.0_f64 * (-mid_suction).exp() * (0.62_f64 + 0.38_f64 * w);

    let le_dist = ((u - 0.14_f64) / 0.15_f64).powi(2) + ((v - 0.52_f64) / 0.34_f64).powi(2);
    let cool_le = -20.0_f64 * (-le_dist).exp();

    let tip_dist = ((u - 0.68_f64) / 0.16_f64).powi(2) + ((v - 0.95_f64) / 0.11_f64).powi(2);
    let hot_tip = 62.0_f64 * (-tip_dist).exp() * (0.75_f64 + 0.25_f64 * (1.0_f64 - w));

    let root_dist = ((u - 0.20_f64) / 0.14_f64).powi(2) + ((v - 0.04_f64) / 0.10_f64).powi(2);
    let hot_root = 58.0_f64 * (-root_dist).exp() * (0.72_f64 + 0.28_f64 * (1.0_f64 - w));

    let te_dist = ((u - 0.92_f64) / 0.11_f64).powi(2) + ((v - 0.70_f64) / 0.22_f64).powi(2);
    let hot_te = 26.0_f64 * (-te_dist).exp() * (0.65_f64 + 0.35_f64 * (1.0_f64 - w));

    let ripple = 2.5_f64 * (PI * u * 2.0_f64).sin() * (PI * v).sin() * (w - 0.5_f64);
    (cool_mid + cool_le + hot_tip + hot_root + hot_te + ripple).clamp(-58.0_f64, 58.0_f64) as f32
}

fn tri_centroid(surf: &SurfaceRenderData, base: usize) -> Option<[f64; 3]> {
    if base + 2 >= surf.indices.len() {
        return None;
    }
    let p0 = *surf.positions_f64.get(surf.indices[base] as usize)?;
    let p1 = *surf.positions_f64.get(surf.indices[base + 1] as usize)?;
    let p2 = *surf.positions_f64.get(surf.indices[base + 2] as usize)?;
    Some([
        (p0[0] + p1[0] + p2[0]) / 3.0_f64,
        (p0[1] + p1[1] + p2[1]) / 3.0_f64,
        (p0[2] + p1[2] + p2[2]) / 3.0_f64,
    ])
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::io::build_demo_turbine_blade;

    #[test]
    fn compare_kpi_deltas_and_pareto_flags() {
        let surf = build_demo_turbine_blade();
        let cmp = CompareState::from_surface(&surf);

        assert_eq!(cmp.mode, CompareMode::Wipe);
        assert!((cmp.wipe_pos - 0.50_f32).abs() < 1.0e-6_f32);
        assert!(cmp.show_surface_lic);
        assert!((cmp.delta_max_k - 60.0_f32).abs() < 1.0e-6_f32);
        assert_eq!(cmp.runs.len(), 14);
        assert_eq!(cmp.run_a_idx, 0);
        assert_eq!(cmp.run_b_idx, 1);
        assert!(!cmp.run_a().unwrap().pareto_optimal);
        assert!(cmp.run_b().unwrap().pareto_optimal);
        assert_eq!(cmp.pareto_count(), 7);

        let mut pareto: Vec<(f64, f64)> = cmp
            .runs
            .iter()
            .filter(|r| r.pareto_optimal)
            .map(|r| (r.cd_counts, r.dp0_loss_pct))
            .collect();
        pareto.sort_by(|a, b| a.0.total_cmp(&b.0));
        for w in pareto.windows(2) {
            assert!(w[0].0 < w[1].0 && w[0].1 > w[1].1);
        }
        for (i, r) in cmp.runs.iter().enumerate() {
            let dominated = cmp.runs.iter().enumerate().any(|(j, o)| {
                j != i
                    && o.cd_counts <= r.cd_counts
                    && o.dp0_loss_pct <= r.dp0_loss_pct
                    && (o.cd_counts < r.cd_counts || o.dp0_loss_pct < r.dp0_loss_pct)
            });
            assert_eq!(r.pareto_optimal, !dominated, "bad pareto flag on {}", r.name);
        }

        let (d_cd, d_dp0, d_tmax, d_eta) = cmp.kpi_deltas();
        assert!((d_cd - (-12.8_f64)).abs() < 1.0e-9_f64);
        assert!((d_dp0 - (-0.51_f64)).abs() < 1.0e-9_f64);
        assert!((d_tmax - (-54.0_f64)).abs() < 1.0e-9_f64);
        assert!((d_eta - 2.25_f64).abs() < 1.0e-9_f64);

        assert_eq!(cmp.delta_vert_scalars.len(), surf.positions_f64.len());
        assert_eq!(cmp.delta_cell_scalars.len(), surf.tri_group_id.len());
        let (mut lo, mut hi) = (f32::INFINITY, f32::NEG_INFINITY);
        for &v in cmp.delta_vert_scalars.iter().chain(&cmp.delta_cell_scalars) {
            assert!(v.is_finite() && (-58.0_f32..=58.0_f32).contains(&v));
            lo = lo.min(v);
            hi = hi.max(v);
        }
        assert!(lo < -35.0_f32 && hi > 25.0_f32);
        assert!(eval_delta_t(0.42_f64, 0.52_f64, 0.85_f64) < -40.0_f32);
        assert!(eval_delta_t(0.68_f64, 0.95_f64, 0.20_f64) > 40.0_f32);
        assert!(eval_delta_t(0.20_f64, 0.04_f64, 0.20_f64) > 35.0_f32);
    }

    #[test]
    fn compare_real_delta_and_zero_lock() {
        let mut surf = build_demo_turbine_blade();
        let n_tris = surf.indices.len() / 3;
        let mut cmp = CompareState::from_surface(&surf);
        assert!(!cmp.real_diff_active);
        assert!(cmp.diff_mapping_mode.is_none());

        // 1. Broadcast zero delta enforces Zero-Lock minimum 1e-3.
        cmp.apply_real_delta_scalars(&surf, &[0.0_f32], "broadcast");
        assert!(cmp.real_diff_active);
        assert_eq!(cmp.diff_mapping_mode.as_deref(), Some("broadcast"));
        assert!((cmp.delta_max_k - 1.0e-3_f32).abs() < 1.0e-6_f32);
        assert_eq!(cmp.delta_cell_scalars.len(), n_tris);
        assert_eq!(cmp.delta_vert_scalars.len(), surf.positions_f64.len());

        // 2. Direct 1:1 triangle deltas set symmetric limit max(|lo|, |hi|).
        let mut direct = vec![0.0_f32; n_tris];
        direct[0] = -12.5_f32;
        if n_tris > 1 {
            direct[n_tris - 1] = 7.0_f32;
        }
        surf.tri_cell_id = vec![0u32; n_tris];
        // Wait: all-zero valid tri_cell_id gathers cell 0; test explicit cell mapping next.
        surf.tri_cell_id.clear();
        cmp.apply_real_delta_scalars(&surf, &direct, "direct_1to1");
        assert!((cmp.delta_max_k - 12.5_f32).abs() < 1.0e-5_f32);

        // 3. Explicit tri_cell_id gather.
        surf.tri_cell_id = (0..n_tris).map(|t| (t % 2) as u32).collect();
        cmp.apply_real_delta_scalars(&surf, &[-4.0_f32, 9.5_f32], "cell_id");
        assert!((cmp.delta_max_k - 9.5_f32).abs() < 1.0e-5_f32);
        assert_eq!(cmp.delta_cell_scalars[0], -4.0_f32);
        if n_tris > 1 {
            assert_eq!(cmp.delta_cell_scalars[1], 9.5_f32);
        }

        // 4. KPI backend update & Pareto push.
        cmp.update_run_kpi_from_backend(false, "Backend-A".into(), 120.0, 2.5, 1300.0);
        assert_eq!(cmp.run_a().unwrap().name, "Backend-A");
        assert!(cmp.run_a().unwrap().pareto_optimal);

        let before = cmp.runs.len();
        cmp.push_opt_pareto_point("Opt-New".into(), 110.0, 2.0);
        assert_eq!(cmp.runs.len(), before + 1);
        assert_eq!(cmp.pareto_count(), 1);
        cmp.push_opt_pareto_point("Opt-New".into(), 160.0, 5.0);
        assert_eq!(cmp.runs.len(), before + 1);
        assert!(!cmp.runs.last().unwrap().pareto_optimal);
    }

    #[test]
    fn apply_real_delta_ignores_all_zero_tri_cell_ids() {
        let mut surf = build_demo_turbine_blade();
        let n_tris = surf.indices.len() / 3;
        assert!(n_tris > 1);
        surf.tri_cell_id = vec![0u32; n_tris];
        let mut deltas: Vec<f32> = (0..n_tris).map(|i| (i as f32) * 0.1_f32 - 5.0_f32).collect();
        deltas[0] = -2.0_f32;
        deltas[1] = 8.5_f32;

        let mut cmp = CompareState::from_surface(&surf);
        cmp.apply_real_delta_scalars(&surf, &deltas, "cell_id_or_direct");
        assert!((cmp.delta_cell_scalars[0] - (-2.0_f32)).abs() < 1.0e-5_f32);
        assert!((cmp.delta_cell_scalars[1] - 8.5_f32).abs() < 1.0e-5_f32);
        assert!(cmp.delta_max_k >= 8.5_f32);
    }
}
