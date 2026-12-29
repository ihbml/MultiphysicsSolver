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
                    match t.to_ascii_lowercase().as_str() {
                        "setup" => cfg.initial_tab = Some(WorkspaceTab::Setup),
                        "cad" => {
                            cfg.initial_tab = Some(WorkspaceTab::Setup);
                            cfg.initial_node.get_or_insert_with(|| "bodies".into());
                        }
                        "meshing" | "mesh" => {
                            cfg.initial_tab = Some(WorkspaceTab::Setup);
                            cfg.initial_node.get_or_insert_with(|| "mesh".into());
                        }
                        "physics" => {
                            cfg.initial_tab = Some(WorkspaceTab::Setup);
                            cfg.initial_node.get_or_insert_with(|| "viscous".into());
                        }
                        "solve" => cfg.initial_tab = Some(WorkspaceTab::Solve),
                        "post" => cfg.initial_tab = Some(WorkspaceTab::Post),
                        "compare" => cfg.initial_tab = Some(WorkspaceTab::Compare),
                        "param" | "opt" | "param_opt" => cfg.initial_tab = Some(WorkspaceTab::ParamOpt),
                        _ => {}
                    }
                }
            }
            "--node" => {
                if let Some(n) = args.next() {
                    cfg.initial_node = Some(n);
                }
            }
            "--hover-demo" => {
                cfg.hover_demo = true;
            }
            "--materials-tab" => {
                if let Some(mt) = args.next() {
                    if mt.eq_ignore_ascii_case("rve") {
                        cfg.materials_simlab = true;
                        cfg.materials_rve = true;
                    } else {
                        cfg.materials_simlab = mt.eq_ignore_ascii_case("simlab");
                    }
                }
            }
            "--size" => {
                if let Some(sz) = args.next() {
                    if let Some((w, h)) = sz.split_once('x') {
                        if let (Ok(wf), Ok(hf)) = (w.parse::<f32>(), h.parse::<f32>()) {
                            cfg.window_size = Some([wf.max(960.0), hf.max(600.0)]);
                        }
                    }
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
    let init_size = cfg.window_size.unwrap_or([1600.0, 960.0]);
    let options = eframe::NativeOptions {
        renderer: eframe::Renderer::Wgpu,
        viewport: egui::ViewportBuilder::default()
            .with_inner_size(init_size)
            .with_min_inner_size([960.0, 600.0])
            .with_title("CFDSolver - Multiphysics CAE Cockpit"),
        ..Default::default()
    };

    eframe::run_native(
        "CFDSolver",
        options,
        Box::new(move |cc| Ok(Box::new(CfdCockpitApp::new(cc, cfg)))),
    )
}
