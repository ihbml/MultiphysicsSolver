//! Pure-Rust CSV, Markdown, and self-contained HTML engineering report exporters.
//!
//! Zero external dependencies: includes a pure-Rust RFC 4648 base64 encoder for inline PNG
//! viewport captures and a crisp inline SVG curve plotter for wall-gradient diagnostics.
//! All generated markup, headers, labels, and units use strict ASCII.

use std::fmt::Write as _;
use std::path::Path;

use crate::state::solve_state::SolveState;
use crate::state::spline_probe::EngineeringProbe;

const BASE64_TABLE: &[u8; 64] =
    b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";

/// User-configurable options for Markdown and HTML engineering report export.
#[derive(Clone, Debug)]
pub struct ReportConfig {
    pub title: String,
    pub engineer: String,
    pub notes: String,
    pub include_viewport_image: bool,
    pub include_mesh_summary: bool,
    pub include_probe_table: bool,
    pub include_svg_plots: bool,
}

impl Default for ReportConfig {
    fn default() -> Self {
        Self {
            title: "CFDSolver Technical Evaluation Report".into(),
            engineer: String::new(),
            notes: String::new(),
            include_viewport_image: true,
            include_mesh_summary: true,
            include_probe_table: true,
            include_svg_plots: true,
        }
    }
}

/// Lightweight borrowed view of cockpit state passed to report exporters.
#[derive(Clone, Debug)]
pub struct ReportSnapshot<'a> {
    pub geometry_name: &'a str,
    pub tri_count: usize,
    pub patch_count: usize,
    pub active_field_label: &'a str,
    pub colormap_label: &'a str,
    pub field_min: f32,
    pub field_max: f32,
    pub mesh_cell_count: usize,
    pub solver_mode: &'a str,
    pub active_modules: Vec<String>,
    pub probe: Option<&'a EngineeringProbe>,
    pub source_tag: &'a str,
}

/// Pure-Rust RFC 4648 standard base64 encoder with `=` padding.
pub fn encode_base64(bytes: &[u8]) -> String {
    let cap = bytes.len().div_ceil(3) * 4;
    let mut out = String::with_capacity(cap);
    for chunk in bytes.chunks(3) {
        let b0 = u32::from(chunk[0]);
        let b1 = if chunk.len() > 1 { u32::from(chunk[1]) } else { 0 };
        let b2 = if chunk.len() > 2 { u32::from(chunk[2]) } else { 0 };
        let triple = (b0 << 16) | (b1 << 8) | b2;
        out.push(BASE64_TABLE[((triple >> 18) & 0x3f) as usize] as char);
        out.push(BASE64_TABLE[((triple >> 12) & 0x3f) as usize] as char);
        if chunk.len() > 1 {
            out.push(BASE64_TABLE[((triple >> 6) & 0x3f) as usize] as char);
        } else {
            out.push('=');
        }
        if chunk.len() > 2 {
            out.push(BASE64_TABLE[(triple & 0x3f) as usize] as char);
        } else {
            out.push('=');
        }
    }
    out
}

fn escape_html(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for ch in s.chars() {
        match ch {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            '\'' => out.push_str("&#39;"),
            c if c.is_ascii() => out.push(c),
            _ => out.push('?'),
        }
    }
    out
}

fn sanitize_ascii(s: &str) -> String {
    s.chars().map(|c| if c.is_ascii() { c } else { '?' }).collect()
}

fn csv_escape(s: &str) -> String {
    let clean = sanitize_ascii(s);
    if clean.contains([',', '"', '\n', '\r']) {
        format!("\"{}\"", clean.replace('"', "\"\""))
    } else {
        clean
    }
}

fn fmt_compact(v: f64) -> String {
    let a = v.abs();
    if a == 0.0 {
        "0".into()
    } else if a >= 1.0e4 || a < 1.0e-2 {
        format!("{v:.2e}")
    } else if a >= 100.0 {
        format!("{v:.1}")
    } else {
        format!("{v:.3}")
    }
}

fn write_text_file(path: &Path, contents: &str) -> Result<(), String> {
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent)
                .map_err(|e| format!("failed to create directory {}: {e}", parent.display()))?;
        }
    }
    std::fs::write(path, contents.as_bytes())
        .map_err(|e| format!("failed to write {}: {e}", path.display()))
}

/// Renders a crisp self-contained ASCII SVG line chart (`640x240`).
pub fn render_svg_curve_plot(
    title: &str,
    x_label: &str,
    y_label: &str,
    xs: &[f64],
    ys: &[f64],
    stroke_hex: &str,
) -> String {
    let (w, h) = (640.0_f64, 240.0_f64);
    let (ml, mr, mt, mb) = (70.0_f64, 22.0_f64, 34.0_f64, 42.0_f64);
    let pw = w - ml - mr;
    let ph = h - mt - mb;

    let pts: Vec<(f64, f64)> = xs
        .iter()
        .zip(ys.iter())
        .filter(|(x, y)| x.is_finite() && y.is_finite())
        .map(|(&x, &y)| (x, y))
        .collect();

    let mut svg = String::with_capacity(2048);
    let _ = write!(
        svg,
        "<svg viewBox=\"0 0 640 240\" width=\"640\" height=\"240\" xmlns=\"http://www.w3.org/2000/svg\" role=\"img\" aria-label=\"{}\">",
        escape_html(title)
    );
    svg.push_str("<rect x=\"0\" y=\"0\" width=\"640\" height=\"240\" fill=\"#ffffff\" stroke=\"#cbd5e1\" stroke-width=\"1\" rx=\"4\"/>");
    let _ = write!(
        svg,
        "<text x=\"{ml:.0}\" y=\"21\" font-family=\"monospace\" font-size=\"13\" font-weight=\"bold\" fill=\"#0f172a\">{}</text>",
        escape_html(title)
    );

    if pts.len() < 2 {
        svg.push_str("<text x=\"320\" y=\"128\" text-anchor=\"middle\" font-family=\"monospace\" font-size=\"12\" fill=\"#64748b\">Insufficient finite data points</text></svg>");
        return svg;
    }

    let (mut xmin, mut xmax) = (f64::INFINITY, f64::NEG_INFINITY);
    let (mut ymin, mut ymax) = (f64::INFINITY, f64::NEG_INFINITY);
    for &(x, y) in &pts {
        xmin = xmin.min(x);
        xmax = xmax.max(x);
        ymin = ymin.min(y);
        ymax = ymax.max(y);
    }
    let dx = (xmax - xmin).abs().max(1.0e-12_f64);
    let dy_raw = (ymax - ymin).abs();
    let pad_y = if dy_raw > 1.0e-12_f64 { dy_raw * 0.08 } else { 1.0 };
    let ylo = ymin - pad_y;
    let yhi = ymax + pad_y;
    let dy = (yhi - ylo).max(1.0e-12_f64);

    // Min/max badge on header line.
    let _ = write!(
        svg,
        "<text x=\"{:.0}\" y=\"21\" text-anchor=\"end\" font-family=\"monospace\" font-size=\"10\" fill=\"#475569\">min={} | max={}</text>",
        w - mr,
        escape_html(&fmt_compact(ymin)),
        escape_html(&fmt_compact(ymax))
    );

    // Gridlines and ticks (5 divisions).
    for k in 0..=4 {
        let f = (k as f64) / 4.0_f64;
        let gx = ml + f * pw;
        let gy = mt + (1.0_f64 - f) * ph;
        let xv = xmin + f * dx;
        let yv = ylo + f * dy;
        let _ = write!(
            svg,
            "<line x1=\"{gx:.1}\" y1=\"{mt:.1}\" x2=\"{gx:.1}\" y2=\"{:.1}\" stroke=\"#e2e8f0\" stroke-width=\"1\"/>",
            mt + ph
        );
        let _ = write!(
            svg,
            "<line x1=\"{ml:.1}\" y1=\"{gy:.1}\" x2=\"{:.1}\" y2=\"{gy:.1}\" stroke=\"#e2e8f0\" stroke-width=\"1\"/>",
            ml + pw
        );
        let _ = write!(
            svg,
            "<text x=\"{gx:.1}\" y=\"{:.1}\" text-anchor=\"middle\" font-family=\"monospace\" font-size=\"10\" fill=\"#475569\">{}</text>",
            mt + ph + 14.0,
            escape_html(&fmt_compact(xv))
        );
        let _ = write!(
            svg,
            "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"end\" font-family=\"monospace\" font-size=\"10\" fill=\"#475569\">{}</text>",
            ml - 6.0,
            gy + 3.0,
            escape_html(&fmt_compact(yv))
        );
    }

    // Plot border and axes.
    let _ = write!(
        svg,
        "<rect x=\"{ml:.1}\" y=\"{mt:.1}\" width=\"{pw:.1}\" height=\"{ph:.1}\" fill=\"none\" stroke=\"#334155\" stroke-width=\"1.2\"/>"
    );

    // Polyline points.
    let mut path_pts = String::with_capacity(pts.len() * 14);
    for (idx, &(x, y)) in pts.iter().enumerate() {
        let sx = ml + ((x - xmin) / dx) * pw;
        let sy = mt + (1.0_f64 - (y - ylo) / dy) * ph;
        if idx > 0 {
            path_pts.push(' ');
        }
        let _ = write!(path_pts, "{sx:.1},{sy:.1}");
    }
    let _ = write!(
        svg,
        "<polyline fill=\"none\" stroke=\"{}\" stroke-width=\"2.1\" stroke-linejoin=\"round\" stroke-linecap=\"round\" points=\"{path_pts}\"/>",
        escape_html(stroke_hex)
    );

    // Axis labels.
    let _ = write!(
        svg,
        "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" font-family=\"monospace\" font-size=\"11\" fill=\"#1e293b\">{}</text>",
        ml + 0.5 * pw,
        h - 8.0,
        escape_html(x_label)
    );
    let _ = write!(
        svg,
        "<text x=\"16\" y=\"{:.1}\" text-anchor=\"middle\" font-family=\"monospace\" font-size=\"11\" fill=\"#1e293b\" transform=\"rotate(-90 16 {:.1})\">{}</text>",
        mt + 0.5 * ph,
        mt + 0.5 * ph,
        escape_html(y_label)
    );

    svg.push_str("</svg>");
    svg
}

/// Exports all samples of an `EngineeringProbe` to pure-ASCII CSV.
pub fn export_probe_csv(path: &Path, probe: &EngineeringProbe) -> Result<(), String> {
    let mut csv = String::with_capacity(256 + probe.samples.len() * 180);
    csv.push_str(
        "idx,s_m,s_norm,x_m,y_m,z_m,nx,ny,nz,patch,T_K,dT_ds_K_m,dT_dn_K_m,q_w_W_m2,HTC_W_m2K,p_Pa,dp_ds_Pa_m,Cp,U_mag_m_s,y_plus,u_plus,tau_w_Pa\n",
    );
    for (i, s) in probe.samples.iter().enumerate() {
        let _ = writeln!(
            csv,
            "{i},{:.6e},{:.6},{:.6e},{:.6e},{:.6e},{:.6},{:.6},{:.6},{},{:.4},{:.6e},{:.6e},{:.6e},{:.6e},{:.4},{:.6e},{:.6},{:.4},{:.4},{:.4},{:.4}",
            s.s_m,
            s.s_norm,
            s.world_pos[0],
            s.world_pos[1],
            s.world_pos[2],
            s.wall_normal[0],
            s.wall_normal[1],
            s.wall_normal[2],
            csv_escape(&s.patch_name),
            s.temp_k,
            s.dt_ds_k_m,
            s.dt_dn_k_m,
            s.q_w_w_m2,
            s.htc_w_m2k,
            s.p_pa,
            s.dp_ds_pa_m,
            s.cp,
            s.u_mag_ms,
            s.y_plus,
            s.u_plus,
            s.tau_w_pa,
        );
    }
    write_text_file(path, &csv)
}

/// Exports solver convergence residuals (`iter,Ux,p,T,k,omega`) to pure-ASCII CSV.
pub fn export_residuals_csv(path: &Path, solve: &SolveState) -> Result<(), String> {
    let mut csv = String::with_capacity(64 + solve.residuals.len() * 88);
    csv.push_str("iter,Ux,p,T,k,omega\n");
    for r in &solve.residuals {
        let _ = writeln!(
            csv,
            "{},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e}",
            r.iter, r.ux, r.p, r.t, r.k, r.omega
        );
    }
    write_text_file(path, &csv)
}

/// Exports a pure-ASCII Markdown engineering evaluation report.
pub fn export_engineering_report_md(
    path: &Path,
    snap: &ReportSnapshot<'_>,
    cfg: &ReportConfig,
    png_rel_path: Option<&str>,
) -> Result<(), String> {
    let mut md = String::with_capacity(4096);
    let _ = writeln!(md, "# {}\n", sanitize_ascii(&cfg.title));
    md.push_str("## Case Metadata\n\n");
    md.push_str("| Field | Value |\n| --- | --- |\n");
    let _ = writeln!(md, "| Engineer | {} |", sanitize_ascii(&cfg.engineer));
    let _ = writeln!(md, "| Source | {} |", sanitize_ascii(snap.source_tag));
    let _ = writeln!(md, "| Geometry | {} |", sanitize_ascii(snap.geometry_name));
    let _ = writeln!(md, "| Solver Mode | {} |", sanitize_ascii(snap.solver_mode));
    let _ = writeln!(md, "| Active Field | {} |", sanitize_ascii(snap.active_field_label));
    let _ = writeln!(md, "| Colormap | {} |", sanitize_ascii(snap.colormap_label));
    let _ = writeln!(
        md,
        "| Field Range | {} -> {} |",
        fmt_compact(f64::from(snap.field_min)),
        fmt_compact(f64::from(snap.field_max))
    );
    let mods = if snap.active_modules.is_empty() {
        "none".to_string()
    } else {
        snap.active_modules.iter().map(|m| sanitize_ascii(m)).collect::<Vec<_>>().join(", ")
    };
    let _ = writeln!(md, "| Active Modules | {mods} |\n");

    if cfg.include_viewport_image {
        if let Some(rel) = png_rel_path {
            let _ = writeln!(md, "## Viewport Capture\n\n![Viewport Capture]({})\n", sanitize_ascii(rel));
        }
    }

    if cfg.include_mesh_summary {
        md.push_str("## Mesh Summary\n\n");
        md.push_str("| Metric | Value |\n| --- | --- |\n");
        let _ = writeln!(md, "| Surface Triangles | {} |", snap.tri_count);
        let _ = writeln!(md, "| Boundary Patches | {} |", snap.patch_count);
        let _ = writeln!(md, "| Volume Cells | {} |\n", snap.mesh_cell_count);
    }

    if !cfg.notes.trim().is_empty() {
        md.push_str("## Engineering Notes\n\n");
        let _ = writeln!(md, "{}\n", sanitize_ascii(cfg.notes.trim()));
    }

    if let Some(probe) = snap.probe {
        let k = &probe.kpis;
        let _ = writeln!(md, "## Probe KPIs: {}\n", sanitize_ascii(&probe.name));
        md.push_str("| Metric | Value | Unit |\n| --- | --- | --- |\n");
        let _ = writeln!(md, "| Probe Kind | {} | - |", probe.kind.label());
        let _ = writeln!(md, "| Total Length | {:.6} | m |", k.total_length_m);
        let _ = writeln!(md, "| T min / mean / max | {:.2} / {:.2} / {:.2} | K |", k.t_min_k, k.t_mean_k, k.t_max_k);
        let _ = writeln!(md, "| max |dT/ds| | {:.3e} | K/m |", k.max_abs_dt_ds);
        let _ = writeln!(md, "| max |dT/dn| | {:.3e} | K/m |", k.max_abs_dt_dn);
        let _ = writeln!(md, "| q_w mean / max | {:.3e} / {:.3e} | W/m^2 |", k.q_w_mean_w_m2, k.q_w_max_w_m2);
        let _ = writeln!(md, "| q_w Line Integral | {:.3e} | W/m |", k.q_line_integral_w_m);
        let _ = writeln!(md, "| Pressure Drop | {:.2} | Pa |", k.p_drop_pa);
        let _ = writeln!(md, "| U_max | {:.2} | m/s |", k.u_max_ms);
        let _ = writeln!(md, "| y+_max | {:.3} | - |\n", k.yplus_max);

        if cfg.include_probe_table && !probe.samples.is_empty() {
            md.push_str("## Probe Samples\n\n");
            md.push_str("| idx | s (m) | Patch | T (K) | dT/ds (K/m) | dT/dn (K/m) | q_w (W/m^2) | HTC (W/(m^2 K)) | p (Pa) | y+ |\n");
            md.push_str("| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |\n");
            for (i, s) in probe.samples.iter().enumerate() {
                let _ = writeln!(
                    md,
                    "| {i} | {:.5} | {} | {:.2} | {:.3e} | {:.3e} | {:.3e} | {:.2} | {:.1} | {:.3} |",
                    s.s_m,
                    sanitize_ascii(&s.patch_name),
                    s.temp_k,
                    s.dt_ds_k_m,
                    s.dt_dn_k_m,
                    s.q_w_w_m2,
                    s.htc_w_m2k,
                    s.p_pa,
                    s.y_plus
                );
            }
            md.push('\n');
        }
    }

    write_text_file(path, &md)
}

/// Exports a self-contained pure-ASCII HTML5 engineering evaluation report with
/// optional base64-embedded PNG viewport capture and inline SVG diagnostic plots.
pub fn export_engineering_report_html(
    path: &Path,
    snap: &ReportSnapshot<'_>,
    cfg: &ReportConfig,
    viewport_png_bytes: Option<&[u8]>,
) -> Result<(), String> {
    let mut html = String::with_capacity(12_288);
    html.push_str("<!DOCTYPE html><html lang=\"en\"><head><meta charset=\"ascii\">");
    let _ = write!(html, "<title>{}</title>", escape_html(&cfg.title));
    html.push_str(
        "<style>\
body{font-family:Segoe UI,Arial,sans-serif;background:#f8fafc;color:#0f172a;margin:24px;line-height:1.45;}\
.page{max-width:980px;margin:0 auto;background:#fff;border:1px solid #cbd5e1;border-radius:6px;padding:24px;}\
h1{margin:0 0 8px 0;font-size:22px;border-bottom:2px solid #0284c7;padding-bottom:8px;}\
h2{margin:20px 0 8px 0;font-size:15px;color:#0f172a;text-transform:uppercase;letter-spacing:0.04em;}\
.meta{display:grid;grid-template-columns:repeat(3,1fr);gap:8px;font-size:12px;background:#f1f5f9;padding:12px;border-radius:4px;}\
.kpis{display:grid;grid-template-columns:repeat(4,1fr);gap:8px;margin-top:8px;}\
.card{border:1px solid #cbd5e1;border-radius:4px;padding:8px 10px;background:#f8fafc;}\
.card .lbl{font-size:11px;color:#475569;}\
.card .val{font-family:monospace;font-size:13px;font-weight:bold;color:#0f172a;margin-top:2px;}\
.notes{background:#fffbeb;border-left:4px solid #d97706;padding:10px 12px;font-size:13px;white-space:pre-wrap;}\
img.vp{max-width:100%;height:auto;border:1px solid #cbd5e1;border-radius:4px;display:block;}\
.plot{margin:10px 0;overflow-x:auto;}\
table{border-collapse:collapse;width:100%;font-size:11px;font-family:monospace;}\
th,td{border:1px solid #cbd5e1;padding:4px 6px;text-align:right;}\
th:nth-child(3),td:nth-child(3){text-align:left;}\
th{background:#e2e8f0;color:#0f172a;}\
@media print{body{background:#fff;margin:0;}.page{border:none;padding:0;}}\
</style></head><body><div class=\"page\">",
    );

    let _ = write!(html, "<h1>{}</h1>", escape_html(&cfg.title));
    let mods = if snap.active_modules.is_empty() {
        "none".to_string()
    } else {
        snap.active_modules.join(", ")
    };

    html.push_str("<div class=\"meta\">");
    for (k, v) in [
        ("Engineer", cfg.engineer.as_str()),
        ("Source", snap.source_tag),
        ("Geometry", snap.geometry_name),
        ("Solver Mode", snap.solver_mode),
        ("Active Field", snap.active_field_label),
        ("Colormap", snap.colormap_label),
        ("Active Modules", mods.as_str()),
    ] {
        let _ = write!(
            html,
            "<div><strong>{}:</strong> {}</div>",
            escape_html(k),
            escape_html(v)
        );
    }
    let _ = write!(
        html,
        "<div><strong>Field Range:</strong> {} -&gt; {}</div></div>",
        escape_html(&fmt_compact(f64::from(snap.field_min))),
        escape_html(&fmt_compact(f64::from(snap.field_max)))
    );

    if cfg.include_viewport_image {
        if let Some(png) = viewport_png_bytes.filter(|b| !b.is_empty()) {
            let b64 = encode_base64(png);
            let _ = write!(
                html,
                "<h2>Viewport Capture</h2><img class=\"vp\" alt=\"Viewport Capture\" src=\"data:image/png;base64,{b64}\"/>"
            );
        }
    }

    if cfg.include_mesh_summary {
        html.push_str("<h2>Mesh Summary</h2><div class=\"kpis\">");
        for (lbl, val) in [
            ("Surface Triangles", snap.tri_count.to_string()),
            ("Boundary Patches", snap.patch_count.to_string()),
            ("Volume Cells", snap.mesh_cell_count.to_string()),
        ] {
            let _ = write!(
                html,
                "<div class=\"card\"><div class=\"lbl\">{}</div><div class=\"val\">{}</div></div>",
                escape_html(lbl),
                escape_html(&val)
            );
        }
        html.push_str("</div>");
    }

    if !cfg.notes.trim().is_empty() {
        let _ = write!(
            html,
            "<h2>Engineering Notes</h2><div class=\"notes\">{}</div>",
            escape_html(cfg.notes.trim())
        );
    }

    if let Some(probe) = snap.probe {
        let k = &probe.kpis;
        let _ = write!(
            html,
            "<h2>Probe KPIs: {} ({})</h2><div class=\"kpis\">",
            escape_html(&probe.name),
            escape_html(probe.kind.label())
        );
        for (lbl, val) in [
            ("Total Length (m)", format!("{:.6}", k.total_length_m)),
            ("T min / max (K)", format!("{:.2} / {:.2}", k.t_min_k, k.t_max_k)),
            ("T mean (K)", format!("{:.2}", k.t_mean_k)),
            ("max |dT/ds| (K/m)", format!("{:.3e}", k.max_abs_dt_ds)),
            ("max |dT/dn| (K/m)", format!("{:.3e}", k.max_abs_dt_dn)),
            ("q_w mean (W/m^2)", format!("{:.3e}", k.q_w_mean_w_m2)),
            ("q_w max (W/m^2)", format!("{:.3e}", k.q_w_max_w_m2)),
            ("Line Integral (W/m)", format!("{:.3e}", k.q_line_integral_w_m)),
            ("Pressure Drop (Pa)", format!("{:.2}", k.p_drop_pa)),
            ("U_max (m/s)", format!("{:.2}", k.u_max_ms)),
            ("y+_max (-)", format!("{:.3}", k.yplus_max)),
        ] {
            let _ = write!(
                html,
                "<div class=\"card\"><div class=\"lbl\">{}</div><div class=\"val\">{}</div></div>",
                escape_html(lbl),
                escape_html(&val)
            );
        }
        html.push_str("</div>");

        if cfg.include_svg_plots && probe.samples.len() >= 2 {
            let xs: Vec<f64> = probe.samples.iter().map(|s| s.s_m).collect();
            let ts: Vec<f64> = probe.samples.iter().map(|s| s.temp_k).collect();
            let dtdns: Vec<f64> = probe.samples.iter().map(|s| s.dt_dn_k_m).collect();
            let qws: Vec<f64> = probe.samples.iter().map(|s| s.q_w_w_m2).collect();

            html.push_str("<h2>Diagnostic Plots</h2>");
            for (title, yl, ys, color) in [
                ("Temperature Profile T(s)", "T (K)", ts.as_slice(), "#dc2626"),
                ("Wall-Normal Gradient dT/dn(s)", "dT/dn (K/m)", dtdns.as_slice(), "#0284c7"),
                ("Convective Heat Flux q_w(s)", "q_w (W/m^2)", qws.as_slice(), "#d97706"),
            ] {
                let svg = render_svg_curve_plot(title, "s (m)", yl, &xs, ys, color);
                let _ = write!(html, "<div class=\"plot\">{svg}</div>");
            }
        }

        if cfg.include_probe_table && !probe.samples.is_empty() {
            html.push_str("<h2>Probe Samples</h2><table><thead><tr>");
            for col in [
                "idx", "s (m)", "Patch", "T (K)", "dT/ds (K/m)", "dT/dn (K/m)",
                "q_w (W/m^2)", "HTC (W/(m^2 K))", "p (Pa)", "y+",
            ] {
                let _ = write!(html, "<th>{}</th>", escape_html(col));
            }
            html.push_str("</tr></thead><tbody>");
            for (i, s) in probe.samples.iter().enumerate() {
                let _ = write!(
                    html,
                    "<tr><td>{i}</td><td>{:.5}</td><td>{}</td><td>{:.2}</td><td>{:.3e}</td><td>{:.3e}</td><td>{:.3e}</td><td>{:.2}</td><td>{:.1}</td><td>{:.3}</td></tr>",
                    s.s_m,
                    escape_html(&s.patch_name),
                    s.temp_k,
                    s.dt_ds_k_m,
                    s.dt_dn_k_m,
                    s.q_w_w_m2,
                    s.htc_w_m2k,
                    s.p_pa,
                    s.y_plus
                );
            }
            html.push_str("</tbody></table>");
        }
    }

    html.push_str("</div></body></html>");
    write_text_file(path, &html)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::io::build_demo_turbine_blade;
    use crate::state::spline_probe::SplineProbeStore;

    fn temp_path(name: &str) -> std::path::PathBuf {
        std::env::temp_dir().join(format!("cfd_report_test_{}_{name}", std::process::id()))
    }

    #[test]
    fn base64_rfc4648_vectors() {
        assert_eq!(encode_base64(b""), "");
        assert_eq!(encode_base64(b"f"), "Zg==");
        assert_eq!(encode_base64(b"fo"), "Zm8=");
        assert_eq!(encode_base64(b"foo"), "Zm9v");
        assert_eq!(encode_base64(b"foob"), "Zm9vYg==");
        assert_eq!(encode_base64(b"fooba"), "Zm9vYmE=");
        assert_eq!(encode_base64(b"foobar"), "Zm9vYmFy");
        assert_eq!(encode_base64(&[0u8, 255, 128, 1]), "AP+AAQ==");
    }

    #[test]
    fn csv_exports_are_ascii_and_complete() {
        let surf = build_demo_turbine_blade();
        let store = SplineProbeStore::from_surface(&surf);
        let probe = store.active().expect("default probe");
        let solve = SolveState::from_surface(&surf);

        let p_csv = temp_path("probe.csv");
        export_probe_csv(&p_csv, probe).expect("write probe csv");
        let p_txt = std::fs::read_to_string(&p_csv).expect("read probe csv");
        assert!(p_txt.is_ascii());
        let p_lines: Vec<&str> = p_txt.lines().collect();
        assert_eq!(p_lines.len(), probe.samples.len() + 1);
        assert!(p_lines[0].starts_with("idx,s_m,s_norm,"));
        let _ = std::fs::remove_file(&p_csv);

        let r_csv = temp_path("residuals.csv");
        export_residuals_csv(&r_csv, &solve).expect("write residuals csv");
        let r_txt = std::fs::read_to_string(&r_csv).expect("read residuals csv");
        assert!(r_txt.is_ascii());
        let r_lines: Vec<&str> = r_txt.lines().collect();
        assert_eq!(r_lines.len(), solve.residuals.len() + 1);
        assert_eq!(r_lines[0], "iter,Ux,p,T,k,omega");
        let _ = std::fs::remove_file(&r_csv);
    }

    #[test]
    fn markdown_and_html_reports_escape_and_embed_assets() {
        let surf = build_demo_turbine_blade();
        let store = SplineProbeStore::from_surface(&surf);
        let probe = store.active().expect("default probe");
        let snap = ReportSnapshot {
            geometry_name: "Turbine_Blade_Rev1",
            tri_count: surf.triangle_count(),
            patch_count: surf.patch_names.len(),
            active_field_label: "Temperature",
            colormap_label: "Inferno",
            field_min: 1073.0,
            field_max: 1413.0,
            mesh_cell_count: 125_000,
            solver_mode: "CHT Steady",
            active_modules: vec!["Viscous".into(), "Energy".into()],
            probe: Some(probe),
            source_tag: "analytic-demo",
        };
        let cfg = ReportConfig {
            title: "Blade Check <script>&\"test\"".into(),
            engineer: "A. Engineer".into(),
            notes: "Check LE <hot> & \"film\" zone.".into(),
            ..ReportConfig::default()
        };

        let md_path = temp_path("report.md");
        export_engineering_report_md(&md_path, &snap, &cfg, Some("vp.png")).expect("write md");
        let md_txt = std::fs::read_to_string(&md_path).expect("read md");
        assert!(md_txt.is_ascii());
        assert!(md_txt.contains("## Mesh Summary"));
        assert!(md_txt.contains("## Probe KPIs:"));
        assert!(md_txt.contains("![Viewport Capture](vp.png)"));
        assert!(md_txt.contains("W/m^2"));
        let _ = std::fs::remove_file(&md_path);

        let html_path = temp_path("report.html");
        let fake_png = [137u8, 80, 78, 71, 13, 10, 26, 10];
        export_engineering_report_html(&html_path, &snap, &cfg, Some(&fake_png)).expect("write html");
        let html_txt = std::fs::read_to_string(&html_path).expect("read html");
        assert!(html_txt.is_ascii());
        assert!(html_txt.contains("<svg viewBox=\"0 0 640 240\""));
        assert!(html_txt.contains("data:image/png;base64,"));
        assert!(html_txt.contains("&lt;script&gt;&amp;&quot;test&quot;"));
        assert!(!html_txt.contains("<script>"));
        assert!(html_txt.contains(&format!("{:.2}", probe.kpis.t_max_k)));
        let _ = std::fs::remove_file(&html_path);
    }
}
