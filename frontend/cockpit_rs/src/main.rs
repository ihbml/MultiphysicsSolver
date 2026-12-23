use std::path::PathBuf;

use cfd_cockpit::app::{CfdCockpitApp, LaunchConfig};
use cfd_cockpit::state::{OverlayMode, ShadingMode, WorkspaceTab};

fn parse_args() -> LaunchConfig {
    let mut cfg = LaunchConfig::default();
    let mut args = std::env::args().skip(1);
    while let Some(arg) = args.next() {
        match arg.as_str() {
            "--screenshot" => {
                if let Some(p) = args.next() {
                    cfg.screenshot_path = Some(PathBuf::from(p));
                }
            }
            "--tab" => {
                if let Some(t) = args.next() {
                    cfg.initial_tab = match t.to_ascii_lowercase().as_str() {
                        "cad" => Some(WorkspaceTab::CadDomain),
                        "meshing" => Some(WorkspaceTab::Meshing),
                        "physics" => Some(WorkspaceTab::Physics),
                        "solve" => Some(WorkspaceTab::Solve),
                        "post" => Some(WorkspaceTab::Post),
                        "compare" => Some(WorkspaceTab::Compare),
                        _ => None,
                    };
                }
            }
            "--shading" => {
                if let Some(s) = args.next() {
                    cfg.initial_shading = match s.to_ascii_lowercase().as_str() {
                        "matcap" => Some(ShadingMode::MatCap),
                        "edges" => Some(ShadingMode::MatCapEdges),
                        "wireframe" => Some(ShadingMode::Wireframe),
                        "xray" => Some(ShadingMode::XRay),
                        "unlit" | "scientific" => Some(ShadingMode::UnlitScientific),
                        _ => None,
                    };
                }
            }
            "--overlays" => {
                if let Some(o) = args.next() {
                    cfg.initial_overlays = match o.to_ascii_lowercase().as_str() {
                        "off" => Some(OverlayMode::Off),
                        "pins" | "on" => Some(OverlayMode::Pins),
                        "bcs" | "expanded" => Some(OverlayMode::ExpandedBcs),
                        _ => None,
                    };
                }
            }
            "--gizmos" => {
                cfg.show_gizmos = Some(true);
            }
            "--pie" => {
                cfg.open_pie_menu = true;
            }
            "--howto" => {
                cfg.open_howto = true;
            }
            "--materials" => {
                cfg.open_material_editor = true;
            }
            "--config" => {
                if let Some(m) = args.next() {
                    cfg.open_config_module = Some(m);
                }
            }
            "--post-mode" => {
                if let Some(pm) = args.next() {
                    cfg.post_mode = Some(pm);
                }
            }
            "--export-report" => {
                if let Some(rp) = args.next() {
                    cfg.export_report_path = Some(PathBuf::from(rp));
                }
            }
            "--cad" => {
                if let Some(cp) = args.next() {
                    cfg.initial_cad_path = Some(PathBuf::from(cp));
                }
            }
            "--theme" => {
                if let Some(th) = args.next() {
                    cfg.initial_theme = cfd_cockpit::ui::theme::CockpitThemeId::from_id_str(&th);
                }
            }
            _ => {}
        }
    }
    cfg
}

fn main() -> eframe::Result<()> {
    let cfg = parse_args();
    let options = eframe::NativeOptions {
        renderer: eframe::Renderer::Wgpu,
        viewport: egui::ViewportBuilder::default()
            .with_inner_size([1600.0, 960.0])
            .with_min_inner_size([960.0, 600.0])
            .with_title("CFDSolver — Multiphysics CAE Cockpit"),
        ..Default::default()
    };

    eframe::run_native(
        "CFDSolver",
        options,
        Box::new(move |cc| Ok(Box::new(CfdCockpitApp::new(cc, cfg)))),
    )
}
