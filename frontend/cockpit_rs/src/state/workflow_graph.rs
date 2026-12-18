//! Pure-Rust state model and validation rules for the Multiphysics Coupling Graph (Milestone M2).

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use crate::state::ActivePhysicsBlock;

const CAD_DEFAULT_POS: [f32; 2] = [20.0_f32, 74.0_f32];
const HEXCORE_DEFAULT_POS: [f32; 2] = [200.0_f32, 74.0_f32];
const PHYSICS_COL_X: f32 = 395.0_f32;
const MATRIX_COL_X: f32 = 625.0_f32;
const MATRIX_BASE_Y: f32 = 70.0_f32;
const SHM_DEFAULT_POS: [f32; 2] = [825.0_f32, 74.0_f32];
const OPT_LOOP_DEFAULT_POS: [f32; 2] = [825.0_f32, 146.0_f32];

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum PortType {
    Geometry,
    Mesh,
    FlowUp,
    EnergyCht,
    Radiation,
    Species,
    Electromagnetics,
    CoupledState,
}

impl PortType {
    pub fn label(&self) -> &'static str {
        match self {
            Self::Geometry => "Geometry",
            Self::Mesh => "Mesh",
            Self::FlowUp => "U, p",
            Self::EnergyCht => "T_wall, q_cht",
            Self::Radiation => "q_rad",
            Self::Species => "Species",
            Self::Electromagnetics => "B, J",
            Self::CoupledState => "Coupled State",
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum GraphNodeKind {
    Cad,
    HexCore,
    PhysicsModule(String),
    CoupledMatrix,
    ShmRing,
    OptimizationLoop,
}

#[derive(Clone, Debug)]
pub struct GraphNode {
    pub id: String,
    pub title: String,
    pub subtitle: String,
    pub kind: GraphNodeKind,
    pub pos: [f32; 2],
    pub accent_category: String,
    pub in_ports: Vec<PortType>,
    pub out_ports: Vec<PortType>,
    pub badges: Vec<String>,
}

#[derive(Clone, Debug)]
pub struct GraphEdge {
    pub id: String,
    pub from_node: String,
    pub from_port: usize,
    pub to_node: String,
    pub to_port: usize,
    pub port_type: PortType,
    pub valid: bool,
    pub warning: Option<String>,
}

#[derive(Clone, Debug, PartialEq, Eq, Default)]
pub enum GraphSelection {
    None,
    Node(String),
    Edge(String),
    #[default]
    ChtInterface,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ChtCouplingParams {
    pub scheme: String,
    pub r_contact_m2kw: f64,
    pub under_relaxation: f64,
    pub max_iter: u32,
    pub last_residual: f64,
}

impl Default for ChtCouplingParams {
    fn default() -> Self {
        Self {
            scheme: "Aitken-Delta2 Robin-Robin".to_string(),
            r_contact_m2kw: 1.2e-4_f64,
            under_relaxation: 0.75_f64,
            max_iter: 50,
            last_residual: 4.2e-6_f64,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DiagnosticSeverity {
    Error,
    Warning,
}

#[derive(Clone, Debug)]
pub struct CouplingDiagnostic {
    pub severity: DiagnosticSeverity,
    pub message: String,
    pub related_node: Option<String>,
}

#[derive(Clone, Debug)]
pub struct WorkflowGraphState {
    pub nodes: Vec<GraphNode>,
    pub edges: Vec<GraphEdge>,
    pub selection: GraphSelection,
    pub cht_params: ChtCouplingParams,
    pub diagnostics: Vec<CouplingDiagnostic>,
    pub pan: [f32; 2],
    pub zoom: f32,
    pub show_opt_stub: bool,
    node_positions: BTreeMap<String, [f32; 2]>,
}

impl Default for WorkflowGraphState {
    fn default() -> Self {
        Self {
            nodes: Vec::new(),
            edges: Vec::new(),
            selection: GraphSelection::default(),
            cht_params: ChtCouplingParams::default(),
            diagnostics: Vec::new(),
            pan: [0.0_f32, 0.0_f32],
            zoom: 1.0_f32,
            show_opt_stub: false,
            node_positions: BTreeMap::new(),
        }
    }
}

impl WorkflowGraphState {
    pub fn set_node_pos(&mut self, node_id: &str, pos: [f32; 2]) {
        self.node_positions.insert(node_id.to_string(), pos);
        if let Some(node) = self.nodes.iter_mut().find(|n| n.id == node_id) {
            node.pos = pos;
        }
    }

    pub fn auto_layout(&mut self) {
        self.node_positions.clear();
        self.pan = [0.0_f32, 0.0_f32];
        self.zoom = 1.0_f32;

        let physics_indices: Vec<usize> = self
            .nodes
            .iter()
            .enumerate()
            .filter_map(|(idx, n)| match n.kind {
                GraphNodeKind::PhysicsModule(_) => Some(idx),
                _ => None,
            })
            .collect();
        let physics_ys = physics_column_positions(physics_indices.len());
        let mut matrix_in_count = 1usize;

        for node in &self.nodes {
            if matches!(node.kind, GraphNodeKind::CoupledMatrix) {
                matrix_in_count = node.in_ports.len();
            }
        }

        for (slot, node_idx) in physics_indices.into_iter().enumerate() {
            if let Some(node) = self.nodes.get_mut(node_idx) {
                node.pos = [PHYSICS_COL_X, physics_ys[slot]];
            }
        }

        for node in &mut self.nodes {
            match node.kind {
                GraphNodeKind::Cad => node.pos = CAD_DEFAULT_POS,
                GraphNodeKind::HexCore => node.pos = HEXCORE_DEFAULT_POS,
                GraphNodeKind::PhysicsModule(_) => {}
                GraphNodeKind::CoupledMatrix => {
                    node.pos = [MATRIX_COL_X, matrix_default_y(matrix_in_count)];
                }
                GraphNodeKind::ShmRing => node.pos = SHM_DEFAULT_POS,
                GraphNodeKind::OptimizationLoop => node.pos = OPT_LOOP_DEFAULT_POS,
            }
        }
    }

    pub fn sync_from_cockpit(
        &mut self,
        surface_name: &str,
        open_edges: usize,
        mesh_rev: u64,
        active_blocks: &[ActivePhysicsBlock],
        overlap_count: usize,
    ) {
        let mut nodes = Vec::with_capacity(active_blocks.len() + 5);
        let mut edges = Vec::with_capacity(active_blocks.len() * 2 + 3);
        let mut diagnostics = Vec::new();

        let has_energy = active_blocks.iter().any(is_energy_block);
        let has_rad = active_blocks.iter().any(is_radiation_block);
        let has_species_or_abl = active_blocks.iter().any(is_species_or_ablation_block);
        let rad_without_energy = has_rad && !has_energy;
        let species_without_energy = has_species_or_abl && !has_energy;

        let cad_title = if open_edges == 0 {
            "01 CAD (Watertight)".to_string()
        } else {
            "01 CAD (Open Edges!)".to_string()
        };
        let cad_subtitle = if surface_name.trim().is_empty() {
            "Geometry".to_string()
        } else {
            surface_name.to_string()
        };
        let cad_badges = if open_edges == 0 {
            vec!["Watertight".to_string()]
        } else {
            vec![format!("{open_edges} open")]
        };
        nodes.push(GraphNode {
            id: "cad".to_string(),
            title: cad_title,
            subtitle: cad_subtitle,
            kind: GraphNodeKind::Cad,
            pos: self.resolve_pos("cad", CAD_DEFAULT_POS),
            accent_category: "cad".to_string(),
            in_ports: Vec::new(),
            out_ports: vec![PortType::Geometry],
            badges: cad_badges,
        });

        nodes.push(GraphNode {
            id: "hexcore".to_string(),
            title: "02 HexCore + BL".to_string(),
            subtitle: format!("rev {mesh_rev} · Solid-Fluid"),
            kind: GraphNodeKind::HexCore,
            pos: self.resolve_pos("hexcore", HEXCORE_DEFAULT_POS),
            accent_category: "mesh".to_string(),
            in_ports: vec![PortType::Geometry],
            out_ports: vec![PortType::Mesh],
            badges: vec![format!("rev {mesh_rev}")],
        });

        let cad_edge_warning = if open_edges > 0 {
            let msg = format!("{open_edges} open CAD edges (not watertight)");
            diagnostics.push(CouplingDiagnostic {
                severity: DiagnosticSeverity::Error,
                message: msg.clone(),
                related_node: Some("cad".to_string()),
            });
            Some(msg)
        } else {
            None
        };
        edges.push(GraphEdge {
            id: "edge:cad->hexcore".to_string(),
            from_node: "cad".to_string(),
            from_port: 0,
            to_node: "hexcore".to_string(),
            to_port: 0,
            port_type: PortType::Geometry,
            valid: cad_edge_warning.is_none(),
            warning: cad_edge_warning,
        });

        let physics_ys = physics_column_positions(active_blocks.len());
        let mut matrix_in_ports = Vec::with_capacity(active_blocks.len().max(1));
        let mut first_rad_node: Option<String> = None;
        let mut first_species_node: Option<String> = None;

        for (idx, block) in active_blocks.iter().enumerate() {
            let node_id = format!("mod:{}", block.module_id);
            let (out_port, accent_category) = classify_module_port(block);
            let is_rad = is_radiation_block(block);
            let is_spec_abl = is_species_or_ablation_block(block);
            if is_rad && first_rad_node.is_none() {
                first_rad_node = Some(node_id.clone());
            }
            if is_spec_abl && first_species_node.is_none() {
                first_species_node = Some(node_id.clone());
            }

            let mut badges = Vec::new();
            let (edge_valid, edge_warning) = if is_rad && rad_without_energy {
                badges.push("No Energy".to_string());
                (
                    false,
                    Some("Radiation requires Energy & CHT equation".to_string()),
                )
            } else if is_spec_abl && species_without_energy {
                badges.push("Check Energy".to_string());
                (
                    true,
                    Some("Species/Ablation typically couples with Energy & CHT".to_string()),
                )
            } else {
                (true, None)
            };

            nodes.push(GraphNode {
                id: node_id.clone(),
                title: block.display_name.clone(),
                subtitle: block.variant.clone(),
                kind: GraphNodeKind::PhysicsModule(block.module_id.clone()),
                pos: self.resolve_pos(&node_id, [PHYSICS_COL_X, physics_ys[idx]]),
                accent_category: accent_category.to_string(),
                in_ports: vec![PortType::Mesh],
                out_ports: vec![out_port],
                badges,
            });

            edges.push(GraphEdge {
                id: format!("edge:hexcore->{node_id}"),
                from_node: "hexcore".to_string(),
                from_port: 0,
                to_node: node_id.clone(),
                to_port: 0,
                port_type: PortType::Mesh,
                valid: true,
                warning: None,
            });

            edges.push(GraphEdge {
                id: format!("edge:{node_id}->matrix"),
                from_node: node_id,
                from_port: 0,
                to_node: "matrix".to_string(),
                to_port: idx,
                port_type: out_port,
                valid: edge_valid,
                warning: edge_warning,
            });
            matrix_in_ports.push(out_port);
        }

        if matrix_in_ports.is_empty() {
            matrix_in_ports.push(PortType::FlowUp);
        }

        let matrix_default = [MATRIX_COL_X, matrix_default_y(matrix_in_ports.len())];
        nodes.push(GraphNode {
            id: "matrix".to_string(),
            title: "04 Coupled FVM Matrix".to_string(),
            subtitle: "JFNK / AMG".to_string(),
            kind: GraphNodeKind::CoupledMatrix,
            pos: self.resolve_pos("matrix", matrix_default),
            accent_category: "solver".to_string(),
            in_ports: matrix_in_ports,
            out_ports: vec![PortType::CoupledState],
            badges: vec![format!("{} dom", active_blocks.len())],
        });

        nodes.push(GraphNode {
            id: "shm".to_string(),
            title: "05 Live SHM Ring".to_string(),
            subtitle: "CFDFLD03".to_string(),
            kind: GraphNodeKind::ShmRing,
            pos: self.resolve_pos("shm", SHM_DEFAULT_POS),
            accent_category: "shm".to_string(),
            in_ports: vec![PortType::CoupledState],
            out_ports: Vec::new(),
            badges: Vec::new(),
        });

        edges.push(GraphEdge {
            id: "edge:matrix->shm".to_string(),
            from_node: "matrix".to_string(),
            from_port: 0,
            to_node: "shm".to_string(),
            to_port: 0,
            port_type: PortType::CoupledState,
            valid: true,
            warning: None,
        });

        if self.show_opt_stub {
            nodes.push(GraphNode {
                id: "opt_loop".to_string(),
                title: "06 Opt DAG (Phase 4)".to_string(),
                subtitle: "Adjoint / MMA / Pareto".to_string(),
                kind: GraphNodeKind::OptimizationLoop,
                pos: self.resolve_pos("opt_loop", OPT_LOOP_DEFAULT_POS),
                accent_category: "opt".to_string(),
                in_ports: vec![PortType::CoupledState],
                out_ports: Vec::new(),
                badges: vec!["Phase 4".to_string()],
            });
            edges.push(GraphEdge {
                id: "edge:matrix->opt_loop".to_string(),
                from_node: "matrix".to_string(),
                from_port: 0,
                to_node: "opt_loop".to_string(),
                to_port: 0,
                port_type: PortType::CoupledState,
                valid: true,
                warning: None,
            });
        }

        if rad_without_energy {
            diagnostics.push(CouplingDiagnostic {
                severity: DiagnosticSeverity::Error,
                message: "Radiation requires Energy & CHT equation".to_string(),
                related_node: first_rad_node,
            });
        }
        if species_without_energy {
            diagnostics.push(CouplingDiagnostic {
                severity: DiagnosticSeverity::Warning,
                message: "Species/Ablation typically couples with Energy & CHT".to_string(),
                related_node: first_species_node,
            });
        }
        if overlap_count > 0 {
            diagnostics.push(CouplingDiagnostic {
                severity: DiagnosticSeverity::Error,
                message: format!("{overlap_count} spatial BC overlap conflict(s)"),
                related_node: Some("matrix".to_string()),
            });
        }

        // Drop cached positions for removed nodes so re-adding uses clean auto layout.
        self.node_positions
            .retain(|id, _| nodes.iter().any(|n| n.id == *id));

        // Reset dangling selection if the referenced node or edge was removed.
        match &self.selection {
            GraphSelection::Node(id) if !nodes.iter().any(|n| n.id == *id) => {
                self.selection = GraphSelection::ChtInterface;
            }
            GraphSelection::Edge(id) if !edges.iter().any(|e| e.id == *id) => {
                self.selection = GraphSelection::ChtInterface;
            }
            _ => {}
        }

        self.nodes = nodes;
        self.edges = edges;
        self.diagnostics = diagnostics;
    }

    pub fn is_valid(&self) -> bool {
        self.error_count() == 0
    }

    pub fn error_count(&self) -> usize {
        self.diagnostics
            .iter()
            .filter(|d| d.severity == DiagnosticSeverity::Error)
            .count()
    }

    fn resolve_pos(&self, node_id: &str, default_pos: [f32; 2]) -> [f32; 2] {
        self.node_positions
            .get(node_id)
            .copied()
            .unwrap_or(default_pos)
    }
}

fn physics_column_positions(count: usize) -> Vec<f32> {
    if count == 0 {
        return Vec::new();
    }
    let (dy, node_h) = match count {
        1 => (56.0_f32, 48.0_f32),
        2 => (64.0_f32, 48.0_f32),
        3 => (56.0_f32, 46.0_f32),
        _ => (43.0_f32, 38.0_f32),
    };
    let center_y = 94.0_f32;
    let total_span = (count.saturating_sub(1) as f32) * dy;
    let start_y = (center_y - (total_span + node_h) * 0.5_f32).max(6.0_f32);
    (0..count)
        .map(|i| start_y + (i as f32) * dy)
        .collect()
}

fn matrix_default_y(in_port_count: usize) -> f32 {
    if in_port_count <= 2 {
        MATRIX_BASE_Y
    } else {
        let extra = ((in_port_count - 2) as f32) * 11.0_f32;
        (MATRIX_BASE_Y - extra).max(24.0_f32)
    }
}

fn classify_module_port(block: &ActivePhysicsBlock) -> (PortType, &'static str) {
    let id = block.module_id.to_ascii_lowercase();
    let name = block.display_name.to_ascii_lowercase();
    let cat = block.ui_category.to_ascii_lowercase();

    if id.contains("rad") || name.contains("rad") || cat.contains("rad") {
        (PortType::Radiation, "radiation")
    } else if id.contains("energy")
        || id.contains("cht")
        || name.contains("energy")
        || name.contains("cht")
        || cat.contains("thermal")
        || cat.contains("energy")
        || cat.contains("battery")
    {
        (PortType::EnergyCht, "energy")
    } else if id.contains("species")
        || id.contains("ablat")
        || name.contains("species")
        || name.contains("ablat")
        || cat.contains("species")
        || cat.contains("react")
        || cat.contains("chem")
        || cat.contains("ablat")
    {
        (PortType::Species, "species")
    } else if id.contains("mhd")
        || id.contains("electromag")
        || name.contains("mhd")
        || name.contains("magnet")
        || name.contains("plasma")
        || cat.contains("mhd")
    {
        (PortType::Electromagnetics, "mhd")
    } else {
        (PortType::FlowUp, "viscous")
    }
}

fn is_energy_block(block: &ActivePhysicsBlock) -> bool {
    let id = block.module_id.to_ascii_lowercase();
    let name = block.display_name.to_ascii_lowercase();
    id.contains("energy") || id.contains("cht") || name.contains("energy") || name.contains("cht")
}

fn is_radiation_block(block: &ActivePhysicsBlock) -> bool {
    let id = block.module_id.to_ascii_lowercase();
    let name = block.display_name.to_ascii_lowercase();
    id.contains("rad") || name.contains("rad")
}

fn is_species_or_ablation_block(block: &ActivePhysicsBlock) -> bool {
    let id = block.module_id.to_ascii_lowercase();
    let name = block.display_name.to_ascii_lowercase();
    id.contains("species")
        || id.contains("ablat")
        || name.contains("species")
        || name.contains("ablat")
}

#[cfg(test)]
mod tests {
    use super::*;

    fn make_block(module_id: &str, display_name: &str, ui_category: &str, variant: &str) -> ActivePhysicsBlock {
        ActivePhysicsBlock {
            module_id: module_id.to_string(),
            display_name: display_name.to_string(),
            ui_category: ui_category.to_string(),
            variant: variant.to_string(),
            expanded: true,
            values: BTreeMap::new(),
        }
    }

    #[test]
    fn sync_adds_and_removes_physics_nodes_bidirectionally() {
        let mut graph = WorkflowGraphState::default();
        let viscous = make_block("Viscous", "Viscous & Turbulence", "flow_turbulence", "k-omega SST");
        let energy = make_block("Energy", "Energy & CHT", "thermal", "Robin-Robin");
        let species = make_block("Species", "Species Chemistry", "species", "Arrhenius 1-Step");

        graph.sync_from_cockpit("TurbineBlade.step", 0, 3, &[viscous.clone(), energy.clone(), species], 0);
        assert!(graph.is_valid());
        assert_eq!(graph.error_count(), 0);
        assert!(graph.nodes.iter().any(|n| n.id == "mod:Viscous"));
        assert!(graph.nodes.iter().any(|n| n.id == "mod:Energy"));
        assert!(graph.nodes.iter().any(|n| n.id == "mod:Species"));
        assert_eq!(graph.nodes.len(), 7);
        assert!(graph.edges.iter().any(|e| e.from_node == "mod:Species" && e.to_node == "matrix"));

        graph.set_node_pos("mod:Species", [410.0_f32, 140.0_f32]);
        graph.selection = GraphSelection::Node("mod:Species".to_string());

        graph.sync_from_cockpit("TurbineBlade.step", 0, 3, &[viscous, energy], 0);
        assert!(graph.is_valid());
        assert!(!graph.nodes.iter().any(|n| n.id == "mod:Species"));
        assert!(!graph.edges.iter().any(|e| e.from_node == "mod:Species"));
        assert_eq!(graph.nodes.len(), 6);
        assert_eq!(graph.selection, GraphSelection::ChtInterface);
    }

    #[test]
    fn radiation_without_energy_flags_invalid_wire() {
        let mut graph = WorkflowGraphState::default();
        let viscous = make_block("Viscous", "k-omega SST", "flow_turbulence", "SST k-omega");
        let rad = make_block("Radiation", "fvDOM Radiation", "radiation", "fvDOM S8");

        graph.sync_from_cockpit("Combustor.step", 0, 1, &[viscous.clone(), rad.clone()], 0);
        assert!(!graph.is_valid());
        assert_eq!(graph.error_count(), 1);
        let rad_edge = graph
            .edges
            .iter()
            .find(|e| e.from_node == "mod:Radiation" && e.to_node == "matrix")
            .expect("radiation edge present");
        assert!(!rad_edge.valid);
        assert!(rad_edge
            .warning
            .as_deref()
            .unwrap_or_default()
            .contains("Energy"));

        let energy = make_block("Energy", "Energy & CHT", "thermal", "Robin-Robin");
        graph.sync_from_cockpit("Combustor.step", 0, 1, &[viscous, energy, rad], 0);
        assert!(graph.is_valid());
        assert_eq!(graph.error_count(), 0);
        let rad_edge_ok = graph
            .edges
            .iter()
            .find(|e| e.from_node == "mod:Radiation" && e.to_node == "matrix")
            .expect("radiation edge still present");
        assert!(rad_edge_ok.valid);
    }
}
