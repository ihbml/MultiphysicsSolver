//! Material SimLab: interactive 0D virtual test bench and 3D RVE homogenization preview.
//! Pure ASCII UI labels, styled strictly from `crate::ui::theme::current_tokens`.

use std::f64::consts::PI;

use egui::{Color32, CornerRadius, Margin, RichText, Stroke};
use egui_plot::{Corner, Legend, Line, LineStyle, Plot, PlotPoints, VLine};

use crate::state::material_studio::{
    eval_law_point, InterpMode, MaterialPropertySpec, ModelSupportBadge, PropertyInputMode,
    PropertyLawKind, SimLabTab,
};
use crate::state::CockpitState;
use crate::ui::hover_explainer::HoverExplainerState;
use crate::ui::theme::{current_tokens, ThemeTokens};

#[derive(Clone, Copy, PartialEq, Eq)]
enum BenchModel { PengRobinsonVsIdeal, JohnsonCookTemp, CarreauYasudaVisc, JcaAcousticAlpha }

impl BenchModel {
    const ALL: [Self; 4] = [Self::PengRobinsonVsIdeal, Self::JohnsonCookTemp, Self::CarreauYasudaVisc, Self::JcaAcousticAlpha];
    fn label(self) -> &'static str {
        match self {
            Self::PengRobinsonVsIdeal => "Peng-Robinson vs Ideal Gas",
            Self::JohnsonCookTemp => "Johnson-Cook (T vs T_compare)",
            Self::CarreauYasudaVisc => "Carreau-Yasuda Viscosity",
            Self::JcaAcousticAlpha => "JCA Acoustic Absorption alpha(f)",
        }
    }
    fn explainer_key(self) -> &'static str {
        match self {
            Self::PengRobinsonVsIdeal => "peng_robinson",
            Self::JohnsonCookTemp => "johnson_cook",
            Self::CarreauYasudaVisc => "carreau_yasuda",
            Self::JcaAcousticAlpha => "jca_poroacoustic",
        }
    }
}

#[derive(Clone, Copy)]
struct Bench0DParams {
    model: BenchModel, t_k: f64, t_compare_k: f64, p_pa: f64,
    strain_rate: f64, shear_rate: f64, absorber_thick_mm: f64,
}

impl Default for Bench0DParams {
    fn default() -> Self {
        Self { model: BenchModel::PengRobinsonVsIdeal, t_k: 300.0, t_compare_k: 750.0, p_pa: 5.0e6, strain_rate: 100.0, shear_rate: 50.0, absorber_thick_mm: 25.0 }
    }
}

pub fn draw_sim_lab(ui: &mut egui::Ui, state: &mut CockpitState, hover: &mut HoverExplainerState) {
    let t = current_tokens(ui.ctx());
    ui.horizontal(|ui| {
        ui.spacing_mut().item_spacing.x = 6.0_f32;
        let cur = state.material_studio.sim_lab.active_tab;
        if sim_tab_btn(ui, &t, cur == SimLabTab::TestBench0D, "0D Test Bench").clicked() { state.material_studio.sim_lab.active_tab = SimLabTab::TestBench0D; }
        if sim_tab_btn(ui, &t, cur == SimLabTab::RveHomogenization, "3D RVE Homogenization").clicked() { state.material_studio.sim_lab.active_tab = SimLabTab::RveHomogenization; }
    });
    ui.add_space(6.0_f32);
    match state.material_studio.sim_lab.active_tab {
        SimLabTab::TestBench0D => draw_test_bench_0d(ui, &t, state, hover),
        SimLabTab::RveHomogenization => draw_rve_panel(ui, &t, state, hover),
    }
}

fn draw_test_bench_0d(ui: &mut egui::Ui, t: &ThemeTokens, state: &CockpitState, hover: &mut HoverExplainerState) {
    let id = egui::Id::new("mat_studio_bench_0d_params");
    let mut cfg = ui.data_mut(|d| d.get_temp::<Bench0DParams>(id)).unwrap_or_default();
    let mat_mw = state.material_studio.selected_material().map_or(28.966, |m| m.molecular_weight.max(1.0));

    card_frame(t).show(ui, |ui| {
        ui.set_min_width(ui.available_width());
        ui.horizontal(|ui| {
            ui.label(RichText::new("Model Family").strong().size(10.0_f32).color(t.text_muted));
            let combo = egui::ComboBox::from_id_salt("sim_lab_bench_model").selected_text(cfg.model.label()).width(240.0_f32).show_ui(ui, |ui| {
                for m in BenchModel::ALL { ui.selectable_value(&mut cfg.model, m, m.label()); }
            });
            hover.hover_key(cfg.model.explainer_key(), &combo.response);
            ui.label(RichText::new(format!("MW = {mat_mw:.2} kg/kmol")).monospace().size(9.0_f32).color(t.text_muted));
        });
        ui.add_space(5.0_f32);
        egui::Grid::new("sim_lab_0d_sliders").num_columns(4).spacing([10.0_f32, 4.0_f32]).show(ui, |ui| {
            ui.label(RichText::new("T [K]").size(9.5_f32).color(t.text_muted));
            ui.add(egui::Slider::new(&mut cfg.t_k, 120.0..=1800.0));
            ui.label(RichText::new("T_compare [K]").size(9.5_f32).color(t.text_muted));
            ui.add(egui::Slider::new(&mut cfg.t_compare_k, 120.0..=2200.0));
            ui.end_row();
            ui.label(RichText::new("p [Pa]").size(9.5_f32).color(t.text_muted));
            ui.add(egui::Slider::new(&mut cfg.p_pa, 1.0e4..=4.0e7).logarithmic(true));
            ui.label(RichText::new("strain_rate [1/s]").size(9.5_f32).color(t.text_muted));
            ui.add(egui::Slider::new(&mut cfg.strain_rate, 1.0e-2..=1.0e5).logarithmic(true));
            ui.end_row();
            ui.label(RichText::new("shear_rate [1/s]").size(9.5_f32).color(t.text_muted));
            ui.add(egui::Slider::new(&mut cfg.shear_rate, 1.0e-2..=1.0e4).logarithmic(true));
            ui.label(RichText::new("absorber_thick [mm]").size(9.5_f32).color(t.text_muted));
            ui.add(egui::Slider::new(&mut cfg.absorber_thick_mm, 1.0..=200.0));
            ui.end_row();
        });
    });

    ui.add_space(6.0_f32);
    card_frame(t).show(ui, |ui| {
        ui.set_min_width(ui.available_width());
        let (x_lbl, y_lbl, n1, p1, n2, p2, marker_x, summary) = compute_bench_curves(cfg, mat_mw);
        ui.label(RichText::new(summary).monospace().size(9.5_f32).color(t.info_col));
        ui.add_space(4.0_f32);
        Plot::new("sim_lab_0d_plot").height(255.0_f32).x_axis_label(x_lbl).y_axis_label(y_lbl)
            .label_formatter(|name, pt| format!("{name}\nx = {:.3e}\ny = {:.3e}", pt.x, pt.y))
            .legend(Legend::default().position(Corner::RightTop).background_alpha(0.78_f32).text_style(egui::TextStyle::Small))
            .show(ui, |plot_ui| {
                plot_ui.line(Line::new(PlotPoints::new(p1)).color(t.info_col).width(2.0_f32).name(n1));
                plot_ui.line(Line::new(PlotPoints::new(p2)).color(t.warn_col).width(1.8_f32).style(LineStyle::dashed_dense()).name(n2));
                if let Some((mx, ml)) = marker_x {
                    plot_ui.vline(VLine::new(mx).color(t.ok_col.gamma_multiply(0.8_f32)).width(1.2_f32).style(LineStyle::dashed_dense()).name(ml));
                }
            });
    });
    ui.data_mut(|d| d.insert_temp(id, cfg));
}

fn draw_rve_panel(ui: &mut egui::Ui, t: &ThemeTokens, state: &mut CockpitState, hover: &mut HoverExplainerState) {
    let status_id = egui::Id::new("mat_studio_rve_job_status");
    let mut rve_job_status = ui.data_mut(|d| d.get_temp::<String>(status_id))
        .unwrap_or_else(|| "Idle - showing analytical Halpin-Tsai + Kozeny-Carman preview".into());

    card_frame(t).show(ui, |ui| {
        ui.set_min_width(ui.available_width());
        let hdr = ui.label(RichText::new("3D RVE Homogenization Inputs (Composite / Porous)").strong().size(10.5_f32).color(t.text_primary));
        hover.hover_key("anisotropic_rve", &hdr);
        ui.add_space(5.0_f32);
        let s = &mut state.material_studio.sim_lab;
        let mut pore_diam_um = s.particle_diam_m * 1.0e6;
        egui::Grid::new("sim_lab_rve_sliders").num_columns(4).spacing([10.0_f32, 4.0_f32]).show(ui, |ui| {
            ui.label(RichText::new("Matrix k [W/m-K]").size(9.5_f32).color(t.text_muted));
            ui.add(egui::Slider::new(&mut s.k_matrix_wm_k, 0.02..=20.0).logarithmic(true));
            ui.label(RichText::new("Fiber k [W/m-K]").size(9.5_f32).color(t.text_muted));
            ui.add(egui::Slider::new(&mut s.k_fiber_wm_k, 1.0..=1000.0).logarithmic(true));
            ui.end_row();
            ui.label(RichText::new("Matrix E [GPa]").size(9.5_f32).color(t.text_muted));
            ui.add(egui::Slider::new(&mut s.e_matrix_gpa, 0.1..=100.0).logarithmic(true));
            ui.label(RichText::new("Fiber E [GPa]").size(9.5_f32).color(t.text_muted));
            ui.add(egui::Slider::new(&mut s.e_fiber_gpa, 5.0..=600.0));
            ui.end_row();
            ui.label(RichText::new("Fiber Vol Frac").size(9.5_f32).color(t.text_muted));
            ui.add(egui::Slider::new(&mut s.fiber_vol_frac, 0.0..=0.85));
            ui.label(RichText::new("Porosity").size(9.5_f32).color(t.text_muted));
            ui.add(egui::Slider::new(&mut s.porosity, 0.05..=0.95));
            ui.end_row();
            ui.label(RichText::new("Fiber Angle [deg]").size(9.5_f32).color(t.text_muted));
            ui.add(egui::Slider::new(&mut s.fiber_angle_deg, 0.0..=180.0));
            ui.label(RichText::new("Pore Diameter [um]").size(9.5_f32).color(t.text_muted));
            if ui.add(egui::Slider::new(&mut pore_diam_um, 1.0..=5000.0).logarithmic(true)).changed() { s.particle_diam_m = pore_diam_um * 1.0e-6; }
            ui.end_row();
        });
    });

    ui.add_space(6.0_f32);
    let rve = state.material_studio.compute_rve_preview();
    let fiber_ang = state.material_studio.sim_lab.fiber_angle_deg;
    let has_mat = state.material_studio.selected_material().is_some();

    card_frame(t).show(ui, |ui| {
        ui.set_min_width(ui.available_width());
        ui.label(RichText::new("Effective Analytical Preview").strong().size(10.5_f32).color(t.text_primary));
        ui.add_space(4.0_f32);
        egui::Grid::new("sim_lab_rve_kpis").num_columns(2).spacing([14.0_f32, 4.0_f32]).show(ui, |ui| {
            kv_row(ui, t, "K_eff [xx, yy, xy]", &format!("[{:.3}, {:.3}, {:.3}] W/m-K", rve.k_tensor[0], rve.k_tensor[1], rve.k_tensor[2]), t.info_col);
            kv_row(ui, t, "k_eff (isotropic mean)", &format!("{:.3} W/m-K", rve.k_eff_iso), t.text_primary);
            kv_row(ui, t, "E1 (longitudinal)", &format!("{:.2} GPa", rve.e1_gpa), t.ok_col);
            kv_row(ui, t, "E2 (transverse)", &format!("{:.2} GPa", rve.e2_gpa), t.text_primary);
            kv_row(ui, t, "Kozeny-Carman K_darcy", &format!("{:.3e} m^2", rve.k_darcy_m2), t.warn_col);
        });

        ui.add_space(6.0_f32);
        let (kxx, kyy, kxy) = (rve.k_tensor[0], rve.k_tensor[1], rve.k_tensor[2]);
        let dir_pts: Vec<[f64; 2]> = (0..=72).map(|i| {
            let deg = (i as f64) * 2.5;
            let (s, c) = deg.to_radians().sin_cos();
            [deg, kxx * c * c + kyy * s * s + 2.0 * kxy * s * c]
        }).collect();
        Plot::new("sim_lab_rve_k_dir_plot").height(135.0_f32).x_axis_label("Orientation theta [deg]").y_axis_label("k(theta) [W/m-K]")
            .show(ui, |plot_ui| {
                plot_ui.line(Line::new(PlotPoints::new(dir_pts)).color(t.info_col).width(1.9_f32).name("k(theta)"));
                plot_ui.vline(VLine::new(fiber_ang).color(t.warn_col).width(1.2_f32).style(LineStyle::dashed_dense()).name("Fiber Axis"));
            });

        ui.add_space(6.0_f32);
        ui.horizontal_wrapped(|ui| {
            ui.spacing_mut().item_spacing.x = 6.0_f32;
            let run_btn = egui::Button::new(RichText::new("Run Exact 3D RVE (Async Job)").size(10.0_f32).color(t.text_primary))
                .fill(t.elevated).stroke(Stroke::new(1.0_f32, t.warn_col.gamma_multiply(0.75_f32))).corner_radius(CornerRadius::same(2));
            if ui.add(run_btn).clicked() {
                rve_job_status = "Queued (preview only): backend sec-19 3D RVE solver pending; analytical preview active.".into();
                state.material_studio.last_status = rve_job_status.clone();
            }
            let apply_btn = egui::Button::new(RichText::new("Apply Result to Material").strong().size(10.0_f32).color(if has_mat { t.primary_cta_fg } else { t.text_muted }))
                .fill(if has_mat { t.primary_cta } else { t.elevated }).stroke(Stroke::NONE).corner_radius(CornerRadius::same(2));
            if ui.add_enabled(has_mat, apply_btn).clicked() {
                state.material_studio.apply_rve_to_selected_material();
                rve_job_status = format!("Applied [Simulated RVE] k_eff = {:.3} W/m-K to selected material.", rve.k_eff_iso);
            }
        });
        ui.add_space(3.0_f32);
        let st_col = if rve_job_status.starts_with("Applied") { t.ok_col } else if rve_job_status.starts_with("Queued") { t.warn_col } else { t.text_muted };
        ui.add(egui::Label::new(RichText::new(&rve_job_status).monospace().size(9.0_f32).color(st_col)).wrap_mode(egui::TextWrapMode::Wrap));
    });
    ui.data_mut(|d| d.insert_temp(status_id, rve_job_status));
}

#[allow(clippy::type_complexity)]
fn compute_bench_curves(cfg: Bench0DParams, mw: f64) -> (&'static str, &'static str, &'static str, Vec<[f64; 2]>, &'static str, Vec<[f64; 2]>, Option<(f64, &'static str)>, String) {
    let n = 80usize;
    match cfg.model {
        BenchModel::PengRobinsonVsIdeal => {
            let (t_lo, t_hi) = (cfg.t_k.min(cfg.t_compare_k).min(200.0).max(100.0), cfg.t_k.max(cfg.t_compare_k).max(800.0));
            let pr = temp_prop(PropertyLawKind::PengRobinson, vec![("tc", 132.63), ("pc", 3.786e6), ("omega", 0.035), ("mw", mw), ("p_pa", cfg.p_pa)]);
            let r_univ = 8.314_462_618;
            let (mut pr_pts, mut id_pts) = (Vec::with_capacity(n), Vec::with_capacity(n));
            for i in 0..n {
                let tk = t_lo + (t_hi - t_lo) * (i as f64 / (n - 1) as f64);
                pr_pts.push([tk, eval_law_point(&pr, tk)]);
                id_pts.push([tk, cfg.p_pa * (mw * 1.0e-3) / (r_univ * tk)]);
            }
            let (rho_pr, rho_id) = (eval_law_point(&pr, cfg.t_k), cfg.p_pa * (mw * 1.0e-3) / (r_univ * cfg.t_k.max(1.0)));
            let summary = format!("At T={:.0} K, p={:.2e} Pa: rho_PR={:.2} | rho_ideal={:.2} kg/m^3 (Z={:.3})", cfg.t_k, cfg.p_pa, rho_pr, rho_id, rho_id / rho_pr.max(1.0e-9));
            ("T [K]", "rho [kg/m^3]", "Peng-Robinson", pr_pts, "Ideal Gas", id_pts, Some((cfg.t_k, "T")), summary)
        }
        BenchModel::JohnsonCookTemp => {
            let jc = temp_prop(PropertyLawKind::JohnsonCookPlasticity, vec![("a", 3.5e8), ("b", 2.75e8), ("n", 0.36), ("c", 0.022), ("eps_dot_0", 1.0), ("eps_dot", cfg.strain_rate)]);
            let soft = |tk: f64| 1.0 - ((tk - 293.15) / (1700.0 - 293.15)).clamp(0.0, 1.0).powf(1.09);
            let (s1, s2) = (soft(cfg.t_k), soft(cfg.t_compare_k));
            let (mut p1, mut p2) = (Vec::with_capacity(n), Vec::with_capacity(n));
            for i in 0..n {
                let ep = 0.5 * (i as f64 / (n - 1) as f64);
                let base_mpa = eval_law_point(&jc, ep) * 1.0e-6;
                p1.push([ep, base_mpa * s1]);
                p2.push([ep, base_mpa * s2]);
            }
            let summary = format!("strain_rate={:.2e} 1/s | thermal factor: T={:.0} K ({s1:.2}) vs T_cmp={:.0} K ({s2:.2})", cfg.strain_rate, cfg.t_k, cfg.t_compare_k);
            ("eps_p [-]", "sigma [MPa]", "Flow @ T", p1, "Flow @ T_compare", p2, None, summary)
        }
        BenchModel::CarreauYasudaVisc => {
            let cy = temp_prop(PropertyLawKind::CarreauYasuda, vec![("eta0", 0.056), ("eta_inf", 0.00345), ("lambda", 3.313), ("a", 2.0), ("n", 0.3568)]);
            let (mut p1, mut p2) = (Vec::with_capacity(n), Vec::with_capacity(n));
            for i in 0..n {
                let lx = -2.0 + 6.0 * (i as f64 / (n - 1) as f64);
                p1.push([lx, eval_law_point(&cy, 10.0_f64.powf(lx))]);
                p2.push([lx, 0.056]);
            }
            let summary = format!("At gamma_dot={:.2e} 1/s: eta={:.4} Pa-s (eta0=0.056, eta_inf=0.00345)", cfg.shear_rate, eval_law_point(&cy, cfg.shear_rate));
            ("log10(gamma_dot [1/s])", "eta [Pa-s]", "Carreau-Yasuda", p1, "Newtonian eta0", p2, Some((cfg.shear_rate.max(1.0e-3).log10(), "Shear Rate")), summary)
        }
        BenchModel::JcaAcousticAlpha => {
            let d_m = (cfg.absorber_thick_mm * 1.0e-3).max(1.0e-4);
            let (mut p1, mut p2) = (Vec::with_capacity(n), Vec::with_capacity(n));
            for i in 0..n {
                let f = 50.0 + 3950.0 * (i as f64 / (n - 1) as f64);
                p1.push([f, jca_absorption(f, d_m)]);
                p2.push([f, jca_absorption(f, 0.5 * d_m)]);
            }
            let summary = format!("Thick={:.1} mm vs {:.1} mm | alpha(1000 Hz) = {:.3}", cfg.absorber_thick_mm, 0.5 * cfg.absorber_thick_mm, jca_absorption(1000.0, d_m));
            ("Frequency f [Hz]", "Absorption alpha [-]", "Thickness L", p1, "Thickness L/2", p2, None, summary)
        }
    }
}

/// Normal-incidence JCA equivalent-fluid absorption alpha(f) in e^(+i*omega*t) convention.
fn jca_absorption(freq_hz: f64, thick_m: f64) -> f64 {
    let (phi, sigma, ai, lv, lt) = (0.94_f64, 2.2e4_f64, 1.08_f64, 6.5e-5_f64, 1.3e-4_f64);
    let (rho0, c0, p0, gamma, pr, mu) = (1.204_f64, 343.2_f64, 101_325.0_f64, 1.4_f64, 0.71_f64, 1.825e-5_f64);
    let omega = (2.0 * PI * freq_hz.max(1.0)).max(1.0);
    let c_sqrt = |re: f64, im: f64| -> (f64, f64) {
        let m = (re * re + im * im).sqrt();
        ((0.5 * (m + re)).max(0.0).sqrt(), im.signum() * (0.5 * (m - re)).max(0.0).sqrt())
    };
    let c_mul = |(a, b): (f64, f64), (c, d): (f64, f64)| (a * c - b * d, a * d + b * c);
    let c_div = |(a, b): (f64, f64), (c, d): (f64, f64)| { let den = (c * c + d * d).max(1.0e-30); ((a * c + b * d) / den, (b * c - a * d) / den) };

    let gv = 4.0 * ai * ai * mu * rho0 * omega / (sigma * sigma * lv * lv * phi * phi);
    let (sv_r, sv_i) = c_sqrt(1.0, gv);
    let kv = sigma * phi / (omega * rho0 * ai);
    let rho_e = (ai * rho0 / phi * (1.0 + kv * sv_i), ai * rho0 / phi * (-kv * sv_r));

    let gt = rho0 * pr * omega * lt * lt / (16.0 * mu);
    let (st_r, st_i) = c_sqrt(1.0, gt);
    let kt = 8.0 * mu / (rho0 * pr * omega * lt * lt);
    let denom = c_div((gamma - 1.0, 0.0), (1.0 + kt * st_i, -kt * st_r));
    let bulk_e = c_div((gamma * p0 / phi, 0.0), (gamma - denom.0, -denom.1));

    let (sq_rho, sq_bulk) = (c_sqrt(rho_e.0, rho_e.1), c_sqrt(bulk_e.0, bulk_e.1));
    let zc = c_mul(sq_rho, sq_bulk);
    let kc = c_div((sq_rho.0 * omega, sq_rho.1 * omega), sq_bulk);
    let (arg_r, arg_i) = (kc.0 * thick_m, (kc.1 * thick_m).clamp(-30.0, 30.0));
    let (exp_p, exp_m, (sn, cs)) = ((-arg_i).exp(), arg_i.exp(), arg_r.sin_cos());
    let (e_pos, e_neg) = ((exp_p * cs, exp_p * sn), (exp_m * cs, -exp_m * sn));
    // Hard-backed layer: Z_s = -i * Z_c * cot(k_c * L) = Z_c * (e^(i*k_c*L) + e^(-i*k_c*L)) / (e^(i*k_c*L) - e^(-i*k_c*L)).
    let zs = c_mul(zc, c_div((e_pos.0 + e_neg.0, e_pos.1 + e_neg.1), (e_pos.0 - e_neg.0, e_pos.1 - e_neg.1)));
    let z0 = rho0 * c0;
    let r = c_div((zs.0 - z0, zs.1), (zs.0 + z0, zs.1));
    (1.0 - (r.0 * r.0 + r.1 * r.1)).clamp(0.0, 1.0)
}

fn temp_prop(law: PropertyLawKind, coeffs: Vec<(&str, f64)>) -> MaterialPropertySpec {
    MaterialPropertySpec {
        key: "sim_bench".into(), label: "Bench".into(), unit: "-".into(), axis_label: "x".into(),
        mode: PropertyInputMode::Equation, law, constant_value: 0.0,
        coeffs: coeffs.into_iter().map(|(k, v)| (k.into(), v)).collect(),
        table_rows: Vec::new(), interp_mode: InterpMode::Linear, expression: String::new(),
        experiment_rows: Vec::new(), experiment_csv_draft: String::new(), fit_result: None,
        badge: ModelSupportBadge::NativeCpp20Gpu, explainer_key: String::new(), enabled: true, x_min: 0.0, x_max: 1.0,
    }
}

fn sim_tab_btn(ui: &mut egui::Ui, t: &ThemeTokens, active: bool, label: &str) -> egui::Response {
    let resp = ui.add(
        egui::Button::new(RichText::new(label).strong().size(10.5_f32).color(if active { t.text_primary } else { t.text_muted }))
            .fill(if active { t.active_pill } else { t.elevated })
            .stroke(Stroke::new(1.0_f32, if active { t.active_border } else { t.hairline }))
            .corner_radius(CornerRadius::same(2)),
    );
    if active {
        let r = resp.rect;
        ui.painter().hline((r.left() + 1.0_f32)..=(r.right() - 1.0_f32), r.bottom() - 1.0_f32, Stroke::new(2.0_f32, t.tab_underline));
    }
    resp
}

fn card_frame(t: &ThemeTokens) -> egui::Frame {
    egui::Frame::new().fill(t.canvas).stroke(Stroke::new(1.0_f32, t.hairline)).corner_radius(CornerRadius::same(2)).inner_margin(Margin::same(8))
}

fn kv_row(ui: &mut egui::Ui, t: &ThemeTokens, key: &str, val: &str, val_col: Color32) {
    ui.label(RichText::new(key).size(9.5_f32).color(t.text_muted));
    ui.label(RichText::new(val).monospace().size(9.5_f32).color(val_col));
    ui.end_row();
}
