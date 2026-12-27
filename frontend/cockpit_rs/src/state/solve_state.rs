//! Live solver telemetry, residual convergence history, and mesh-quality histogram state.

use crate::io::{CfdMsh02Owned, SurfaceRenderData};

const NON_ORTHO_MIN: f32 = 0.0_f32;
const NON_ORTHO_MAX: f32 = 75.0_f32;
const SKEW_MIN: f32 = 0.0_f32;
const SKEW_MAX: f32 = 4.5_f32;
const AR_MIN: f32 = 1.0_f32;
const AR_MAX: f32 = 25.0_f32;
const SEED_ITERATIONS: u32 = 142;

#[derive(Clone, Debug)]
pub struct ResidualPoint {
    pub iter: u32,
    pub ux: f64,
    pub p: f64,
    pub t: f64,
    pub k: f64,
    pub omega: f64,
}

#[derive(Clone, Debug)]
pub struct MeshQualityMetrics {
    pub non_ortho_hist: [u32; 16],
    pub skew_hist: [u32; 16],
    pub ar_hist: [u32; 16],
    pub mean_non_ortho: f32,
    pub max_non_ortho: f32,
    pub mean_skew: f32,
    pub max_skew: f32,
    pub mean_ar: f32,
    pub max_ar: f32,
    pub worst_cell_id: usize,
    pub worst_cell_pos: [f64; 3],
    pub worst_skew: f32,
    pub worst_yplus: f32,
    pub nan_count: usize,
}

#[derive(Clone, Debug)]
pub struct SolveState {
    pub running: bool,
    pub paused: bool,
    pub iteration: u32,
    pub max_iterations: u32,
    pub target_residual: f64,
    pub courant_max: f64,
    pub dt_s: f64,
    pub mass_imbalance: f64,
    pub peak_temp_k: f64,
    pub shm_ring_name: String,
    pub shm_connected: bool,
    pub shm_last_seq: u64,
    pub shm_fields: Vec<String>,
    pub shm_sim_time: f64,
    pub is_demo_data: bool,
    pub residuals: Vec<ResidualPoint>,
    pub quality: MeshQualityMetrics,
}

impl SolveState {
    /// Seeds 142 converging residual samples, 16-bin mesh-quality histograms, and anchors
    /// `worst_cell_pos` onto the leading-edge mid-span triangle of `surf`.
    pub fn from_surface(surf: &SurfaceRenderData) -> Self {
        let mut residuals = Vec::with_capacity(SEED_ITERATIONS as usize);
        for iter in 1..=SEED_ITERATIONS {
            residuals.push(synth_residual(iter));
        }

        let worst_cell_pos = leading_edge_midspan_pos(surf);
        let quality = MeshQualityMetrics {
            non_ortho_hist: [
                18_420, 46_850, 92_300, 118_600, 96_400, 62_100, 34_800, 19_200,
                10_400, 5_600, 2_840, 1_420, 680, 310, 128, 42,
            ],
            skew_hist: [
                142_600, 168_900, 112_400, 48_200, 21_500, 9_800, 4_200, 1_850,
                790, 340, 160, 74, 38, 19, 11, 2,
            ],
            ar_hist: [
                82_400, 126_500, 104_200, 68_900, 44_100, 28_600, 19_400, 13_800,
                9_200, 6_100, 3_900, 2_400, 1_480, 820, 410, 190,
            ],
            mean_non_ortho: 18.4_f32,
            max_non_ortho: 68.2_f32,
            mean_skew: 0.42_f32,
            max_skew: 4.21_f32,
            mean_ar: 5.8_f32,
            max_ar: 23.4_f32,
            worst_cell_id: 482_910,
            worst_cell_pos,
            worst_skew: 4.21_f32,
            worst_yplus: 0.94_f32,
            nan_count: 0,
        };

        let last_p = residuals.last().map(|r| r.p).unwrap_or(1.0e-5_f64);
        Self {
            running: false,
            paused: false,
            iteration: SEED_ITERATIONS,
            max_iterations: 1000,
            target_residual: 1.0e-6_f64,
            courant_max: 0.84_f64,
            dt_s: 1.25e-5_f64,
            mass_imbalance: (last_p * 0.04_f64).max(1.0e-12_f64),
            peak_temp_k: 1413.2_f64,
            shm_ring_name: "cfd_cockpit_residuals".into(),
            shm_connected: false,
            shm_last_seq: 0,
            shm_fields: Vec::new(),
            shm_sim_time: 0.0_f64,
            is_demo_data: true,
            residuals,
            quality,
        }
    }

    /// Replaces histograms, means, maxes, `worst_cell_id`, `worst_skew`, and `nan_count`
    /// from a parsed `CFDMSH02` quality payload while keeping `worst_cell_pos` anchored.
    pub fn ingest_cfdmsh02(&mut self, msh: &CfdMsh02Owned) {
        let (non_ortho_hist, mean_non_ortho, max_non_ortho, _) =
            accumulate_metric(&msh.non_orthogonality, NON_ORTHO_MIN, NON_ORTHO_MAX);
        let (skew_hist, mean_skew, max_skew, worst_skew_entry) =
            accumulate_metric(&msh.skewness, SKEW_MIN, SKEW_MAX);
        let (ar_hist, mean_ar, max_ar, _) =
            accumulate_metric(&msh.aspect_ratio, AR_MIN, AR_MAX);

        let n_check = msh
            .n_cells
            .max(msh.skewness.len())
            .max(msh.non_orthogonality.len())
            .max(msh.aspect_ratio.len())
            .max(msh.volume.len());
        let mut nan_count = 0usize;
        for i in 0..n_check {
            let bad = matches!(msh.skewness.get(i), Some(v) if !v.is_finite())
                || matches!(msh.non_orthogonality.get(i), Some(v) if !v.is_finite())
                || matches!(msh.aspect_ratio.get(i), Some(v) if !v.is_finite())
                || matches!(msh.volume.get(i), Some(v) if !v.is_finite())
                || matches!(msh.wsrd_weights.get(i), Some(v) if !v.is_finite())
                || matches!(msh.amips_energy.get(i), Some(v) if !v.is_finite());
            if bad {
                nan_count += 1;
            }
        }

        let (worst_cell_id, worst_skew) = worst_skew_entry.unwrap_or((0, 0.0_f32));
        self.quality.non_ortho_hist = non_ortho_hist;
        self.quality.skew_hist = skew_hist;
        self.quality.ar_hist = ar_hist;
        self.quality.mean_non_ortho = mean_non_ortho;
        self.quality.max_non_ortho = max_non_ortho;
        self.quality.mean_skew = mean_skew;
        self.quality.max_skew = max_skew;
        self.quality.mean_ar = mean_ar;
        self.quality.max_ar = max_ar;
        self.quality.worst_cell_id = worst_cell_id;
        self.quality.worst_skew = worst_skew;
        self.quality.nan_count = nan_count;
        self.is_demo_data = false;
    }

    /// Clears demo residuals and resets live counters before starting a real solver run.
    pub fn clear_for_real_run(&mut self) {
        self.residuals.clear();
        self.iteration = 0;
        self.mass_imbalance = 0.0_f64;
        self.courant_max = 0.0_f64;
        self.is_demo_data = false;
    }

    /// Advances the demo convergence history by one iteration when running and unpaused.
    pub fn step_demo_iteration(&mut self) {
        if !self.running || self.paused || self.iteration >= self.max_iterations {
            return;
        }
        self.iteration += 1;
        let pt = synth_residual(self.iteration);
        self.mass_imbalance = (pt.p * 0.04_f64).max(1.0e-12_f64);
        self.courant_max = 0.80_f64 + 0.08_f64 * (f64::from(self.iteration) * 0.13_f64).sin();
        self.peak_temp_k = 1413.2_f64 - 0.8_f64 * (-f64::from(self.iteration) * 0.02_f64).exp();
        self.residuals.push(pt);
        if self.iteration >= self.max_iterations {
            self.running = false;
        }
    }

    /// Ingests one live residual sample from backend IPC/SHM, retaining previous `k`/`omega`.
    pub fn ingest_live_residual(
        &mut self,
        iter: u32,
        res_u: f64,
        res_p: f64,
        res_t: f64,
        courant_max: f64,
        max_cont_err: f64,
    ) {
        self.iteration = iter;
        self.courant_max = courant_max;
        self.mass_imbalance = max_cont_err;
        self.is_demo_data = false;
        let (prev_k, prev_omega) = self
            .residuals
            .last()
            .map(|r| (r.k, r.omega))
            .unwrap_or((1.0e-5_f64, 1.0e-5_f64));
        let pt = ResidualPoint {
            iter,
            ux: res_u,
            p: res_p,
            t: res_t,
            k: prev_k,
            omega: prev_omega,
        };
        if let Some(last) = self.residuals.last_mut() {
            if last.iter == iter {
                *last = pt;
                return;
            }
        }
        self.residuals.push(pt);
    }

    /// Updates `quality.worst_cell_pos` when all three coordinates are finite.
    pub fn set_worst_cell_center(&mut self, pos: [f64; 3]) {
        if pos.iter().all(|v| v.is_finite()) {
            self.quality.worst_cell_pos = pos;
        }
    }
}

fn synth_residual(iter: u32) -> ResidualPoint {
    let t = f64::from(iter.saturating_sub(1));
    let ripple = |freq: f64, phase: f64| -> f64 {
        1.0_f64 + 0.16_f64 * (t * freq + phase).sin() + 0.07_f64 * (t * freq * 2.17_f64 + phase).cos()
    };
    ResidualPoint {
        iter,
        ux: (1.2e-1_f64 * (-0.082_f64 * t).exp() * ripple(0.31_f64, 0.0_f64)).max(5.0e-7_f64),
        p: (2.8e-1_f64 * (-0.068_f64 * t).exp() * ripple(0.27_f64, 1.1_f64)).max(1.0e-6_f64),
        t: (9.5e-2_f64 * (-0.076_f64 * t).exp() * ripple(0.19_f64, 2.3_f64)).max(6.0e-7_f64),
        k: (1.4e-1_f64 * (-0.078_f64 * t).exp() * ripple(0.23_f64, 0.7_f64)).max(6.0e-7_f64),
        omega: (1.1e-1_f64 * (-0.075_f64 * t).exp() * ripple(0.29_f64, 1.9_f64)).max(7.0e-7_f64),
    }
}

fn accumulate_metric(
    values: &[f32],
    lo: f32,
    hi: f32,
) -> ([u32; 16], f32, f32, Option<(usize, f32)>) {
    let mut hist = [0u32; 16];
    let mut sum = 0.0_f64;
    let mut count = 0usize;
    let mut worst: Option<(usize, f32)> = None;
    let span = (hi - lo).max(1.0e-6_f32);

    for (idx, &val) in values.iter().enumerate() {
        if !val.is_finite() {
            continue;
        }
        let frac = ((val - lo) / span).clamp(0.0_f32, 0.999_999_f32);
        let bin = (frac * 16.0_f32) as usize;
        hist[bin] += 1;
        sum += f64::from(val);
        count += 1;
        if worst.map_or(true, |(_, cur)| val > cur) {
            worst = Some((idx, val));
        }
    }

    if count == 0 {
        (hist, 0.0_f32, 0.0_f32, None)
    } else {
        let mean = (sum / (count as f64)) as f32;
        let max_val = worst.map(|(_, v)| v).unwrap_or(0.0_f32);
        (hist, mean, max_val, worst)
    }
}

fn leading_edge_midspan_pos(surf: &SurfaceRenderData) -> [f64; 3] {
    let target = [
        surf.aabb_min[0],
        0.5_f64 * (surf.aabb_min[1] + surf.aabb_max[1]),
        0.5_f64 * (surf.aabb_min[2] + surf.aabb_max[2]),
    ];
    let n_tris = surf.tri_group_id.len().min(surf.indices.len() / 3);
    if n_tris == 0 {
        return [
            0.5_f64 * (surf.aabb_min[0] + surf.aabb_max[0]),
            target[1],
            target[2],
        ];
    }

    let mut best_pos = target;
    let mut best_dist_sq = f64::INFINITY;
    for t in 0..n_tris {
        let base = t * 3;
        let p0 = surf.positions_f64[surf.indices[base] as usize];
        let p1 = surf.positions_f64[surf.indices[base + 1] as usize];
        let p2 = surf.positions_f64[surf.indices[base + 2] as usize];
        let c = [
            (p0[0] + p1[0] + p2[0]) / 3.0_f64,
            (p0[1] + p1[1] + p2[1]) / 3.0_f64,
            (p0[2] + p1[2] + p2[2]) / 3.0_f64,
        ];
        let dx = c[0] - target[0];
        let dy = c[1] - target[1];
        let dz = c[2] - target[2];
        let dist_sq = dx * dx + dy * dy + dz * dz;
        if dist_sq < best_dist_sq {
            best_dist_sq = dist_sq;
            best_pos = c;
        }
    }
    best_pos
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::io::build_demo_turbine_blade;

    #[test]
    fn ingest_cfdmsh02_builds_accurate_histograms_and_worst_cell() {
        let surf = build_demo_turbine_blade();
        let mut state = SolveState::from_surface(&surf);
        assert_eq!(state.residuals.len(), 142);
        assert_eq!(state.quality.worst_cell_id, 482_910);
        assert!((state.quality.worst_skew - 4.21_f32).abs() < 1.0e-3_f32);
        let anchored_pos = state.quality.worst_cell_pos;

        let msh = CfdMsh02Owned {
            version: 1,
            n_cells: 5,
            skewness: vec![0.2_f32, 0.5_f32, 3.9_f32, f32::NAN, 1.1_f32],
            non_orthogonality: vec![5.0_f32, 15.0_f32, 62.0_f32, 10.0_f32, 30.0_f32],
            aspect_ratio: vec![1.5_f32, 4.0_f32, 22.0_f32, 2.5_f32, 8.0_f32],
            volume: vec![1.0e-6_f32; 5],
            wsrd_weights: vec![1.0_f32; 5],
            amips_energy: vec![3.0_f32; 5],
            folded_faces: vec![2],
            summary_json: serde_json::json!({}),
        };

        state.ingest_cfdmsh02(&msh);
        assert_eq!(state.quality.nan_count, 1);
        assert_eq!(state.quality.worst_cell_id, 2);
        assert!((state.quality.worst_skew - 3.9_f32).abs() < 1.0e-5_f32);
        assert!((state.quality.max_skew - 3.9_f32).abs() < 1.0e-5_f32);
        assert!((state.quality.mean_skew - 1.425_f32).abs() < 1.0e-4_f32);
        assert_eq!(state.quality.skew_hist.iter().sum::<u32>(), 4);
        assert_eq!(state.quality.non_ortho_hist.iter().sum::<u32>(), 5);
        assert!((state.quality.max_non_ortho - 62.0_f32).abs() < 1.0e-4_f32);
        assert!((state.quality.mean_non_ortho - 24.4_f32).abs() < 1.0e-4_f32);
        assert_eq!(state.quality.ar_hist.iter().sum::<u32>(), 5);
        assert!((state.quality.max_ar - 22.0_f32).abs() < 1.0e-4_f32);
        assert!((state.quality.mean_ar - 7.6_f32).abs() < 1.0e-4_f32);
        assert_eq!(state.quality.worst_cell_pos, anchored_pos);
    }

    #[test]
    fn ingest_live_residual_and_worst_cell_center() {
        let surf = build_demo_turbine_blade();
        let mut state = SolveState::from_surface(&surf);
        let orig_len = state.residuals.len();
        let orig_k = state.residuals.last().unwrap().k;
        let orig_omega = state.residuals.last().unwrap().omega;

        state.ingest_live_residual(143, 1.0e-4, 2.0e-4, 3.0e-4, 0.72, 1.5e-6);
        assert_eq!(state.residuals.len(), orig_len + 1);
        assert_eq!(state.iteration, 143);
        assert!((state.courant_max - 0.72).abs() < 1.0e-12);
        assert!((state.mass_imbalance - 1.5e-6).abs() < 1.0e-12);
        let last = state.residuals.last().unwrap();
        assert_eq!((last.iter, last.k, last.omega), (143, orig_k, orig_omega));

        state.ingest_live_residual(143, 5.0e-5, 6.0e-5, 7.0e-5, 0.65, 9.0e-7);
        assert_eq!(state.residuals.len(), orig_len + 1);
        assert!((state.residuals.last().unwrap().ux - 5.0e-5).abs() < 1.0e-12);

        let before = state.quality.worst_cell_pos;
        state.set_worst_cell_center([f64::NAN, 0.0, 0.0]);
        assert_eq!(state.quality.worst_cell_pos, before);
        state.set_worst_cell_center([0.1, 0.2, 0.3]);
        assert_eq!(state.quality.worst_cell_pos, [0.1, 0.2, 0.3]);
    }
}
