//! Central Single-Source-of-Truth state for the CFDSolver Cockpit.

pub mod backend_session;
pub mod compare_state;
pub mod gizmos;
pub mod material_studio;
pub mod physics_catalog;
pub mod physics_catalog_ext;
pub mod post_state;
pub mod post_viz_state;
pub mod rule_dsl;
pub mod setup_tree;
pub mod solve_state;
pub mod spatial_rules;
pub mod spline_probe;
pub mod spline_probe_eval;
pub mod viz_presets;
pub mod workflow_graph;

use std::collections::BTreeMap;

use crate::io::{build_demo_turbine_blade, load_materials_db, MaterialEntry, SurfaceRenderData};
use crate::ipc::{ModuleSchema, RevisionClock, SystemHelloResult};
use crate::render::colormaps::ColormapId;
use crate::state::backend_session::BackendSessionState;
use crate::state::compare_state::CompareState;
use crate::state::gizmos::ActorGizmoState;
use crate::state::post_state::{PostState, ScalarFieldId};
use crate::state::solve_state::SolveState;
use crate::state::spatial_rules::SpatialRuleStore;
use crate::state::workflow_graph::WorkflowGraphState;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum WorkspaceTab {
    Setup,
    Solve,
    Post,
    Compare,
    ParamOpt,
}

impl WorkspaceTab {
    pub const ALL: [Self; 5] = [
        Self::Setup,
        Self::Solve,
        Self::Post,
        Self::Compare,
        Self::ParamOpt,
    ];

    pub fn label(self) -> &'static str {
        match self {
            Self::Setup => "Setup",
            Self::Solve => "Solve",
            Self::Post => "Post",
            Self::Compare => "Compare",
            Self::ParamOpt => "Param & Opt",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ShadingMode {
    MatCap,
    MatCapEdges,
    Wireframe,
    XRay,
    UnlitScientific,
}

impl ShadingMode {
    pub fn label(self) -> &'static str {
        match self {
            Self::MatCap => "MatCap",
            Self::MatCapEdges => "Shaded + Edges",
            Self::Wireframe => "Wireframe",
            Self::XRay => "X-Ray",
            Self::UnlitScientific => "Unlit Scientific",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OverlayMode {
    Off,
    Pins,
    ExpandedBcs,
}

impl OverlayMode {
    pub fn label(self) -> &'static str {
        match self {
            Self::Off => "Overlays: Off",
            Self::Pins => "Overlays: On",
            Self::ExpandedBcs => "Overlays: BCs",
        }
    }

    pub fn cycle(self) -> Self {
        match self {
            Self::Off => Self::Pins,
            Self::Pins => Self::ExpandedBcs,
            Self::ExpandedBcs => Self::Off,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ScalePreset {
    FiveMeters,
    ThreeHundredMm,
    FourMm,
    SixtyUm,
    OneUm,
}

impl ScalePreset {
    pub const ALL: [Self; 5] = [
        Self::FiveMeters,
        Self::ThreeHundredMm,
        Self::FourMm,
        Self::SixtyUm,
        Self::OneUm,
    ];

    pub fn label(self) -> &'static str {
        match self {
            Self::FiveMeters => "5m",
            Self::ThreeHundredMm => "300mm",
            Self::FourMm => "4mm",
            Self::SixtyUm => "60µm",
            Self::OneUm => "1µm",
        }
    }

    pub fn distance_m(self) -> f64 {
        match self {
            Self::FiveMeters => 5.0,
            Self::ThreeHundredMm => 0.30,
            Self::FourMm => 0.004,
            Self::SixtyUm => 60e-6,
            Self::OneUm => 1e-6,
        }
    }
}

#[derive(Debug, Clone)]
pub enum ParamValue {
    Float(f64),
    Bool(bool),
    Text(String),
}

#[derive(Debug, Clone)]
pub struct ActivePhysicsBlock {
    pub module_id: String,
    pub display_name: String,
    pub ui_category: String,
    pub variant: String,
    pub expanded: bool,
    pub values: BTreeMap<String, ParamValue>,
}

impl ActivePhysicsBlock {
    pub fn from_schema(schema: &ModuleSchema) -> Self {
        let mut values = BTreeMap::new();
        for (k, p) in &schema.parameters {
            let val = match p.param_type.as_str() {
                "float" | "int" => ParamValue::Float(p.default.as_f64().unwrap_or(0.0)),
                "bool" => ParamValue::Bool(p.default.as_bool().unwrap_or(false)),
                _ => ParamValue::Text(
                    p.default
                        .as_str()
                        .map(ToOwned::to_owned)
                        .unwrap_or_else(|| p.options.first().cloned().unwrap_or_default()),
                ),
            };
            values.insert(k.clone(), val);
        }
        Self {
            module_id: schema.module_id.clone(),
            display_name: schema.display_name.clone(),
            ui_category: schema.ui_category.clone(),
            variant: schema.default_variant.clone(),
            expanded: true,
            values,
        }
    }
}

#[derive(Debug, Clone)]
pub struct PatchEntry {
    pub id: u32,
    pub name: String,
    pub bc_type: String,
    pub visible: bool,
    pub triangle_count: usize,
}

#[derive(Debug, Clone)]
pub enum UndoAction {
    AddBlock(String),
    RemoveBlock(ActivePhysicsBlock),
    SelectPatch { prev: Option<u32>, next: Option<u32> },
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum BackendStatus {
    Connecting,
    Ready(String),
    Error(String),
}

pub struct CockpitState {
    pub tab: WorkspaceTab,
    pub zen_mode: bool,
    pub shading: ShadingMode,
    pub show_grid: bool,
    pub show_open_edge_warnings: bool,
    pub overlay_mode: OverlayMode,
    pub show_flow_arrows: bool,
    pub show_right_panel: bool,
    pub show_graph_drawer: bool,
    pub show_log_drawer: bool,
    pub command_palette_open: bool,
    pub command_palette_query: String,
    pub config_modal_module_id: Option<String>,
    pub howto_open: bool,
    pub import_unit: String,
    pub import_cad_requested: bool,

    pub backend_status: BackendStatus,
    pub backend: BackendSessionState,
    pub hello: Option<SystemHelloResult>,
    pub schema_catalog: Vec<ModuleSchema>,
    pub active_blocks: Vec<ActivePhysicsBlock>,
    pub revisions: RevisionClock,

    pub materials: Vec<MaterialEntry>,
    pub selected_fluid_material: String,
    pub selected_solid_material: String,

    pub surface: SurfaceRenderData,
    pub surface_dirty: bool,
    pub viewport_dirty: bool,
    pub previz_dirty: bool,
    pub face_style_dirty: bool,
    pub sci_lut_dirty: bool,
    pub sci_field_dirty: bool,
    pub custom_field_upload_pending: bool,
    pub patches: Vec<PatchEntry>,
    pub selected_patch: Option<u32>,
    pub hovered_patch: Option<u32>,
    pub focused_rule_id: Option<String>,

    pub spatial_rules: SpatialRuleStore,
    pub setup_tree: setup_tree::SetupTreeState,
    pub material_studio: material_studio::MaterialStudioState,
    pub gizmos: ActorGizmoState,
    pub graph: WorkflowGraphState,
    pub post: PostState,
    pub solve: SolveState,
    pub compare: CompareState,

    pub adapter_name: String,
    pub last_status_msg: String,
    pub ui_theme: crate::ui::theme::CockpitThemeId,
    pub theme_dirty: bool,
    pub cursor_world_pos: Option<[f64; 3]>,
    pub toasts: Vec<crate::ui::toasts::ToastEntry>,
    pub undo_stack: Vec<UndoAction>,
    pub redo_stack: Vec<UndoAction>,
}

fn seed_default_physics_blocks() -> Vec<ActivePhysicsBlock> {
    let mut v_params = BTreeMap::new();
    v_params.insert("turbulence_intensity_pct".into(), ParamValue::Float(5.0));
    v_params.insert("target_y_plus".into(), ParamValue::Float(0.9));
    let mut e_params = BTreeMap::new();
    e_params.insert("r_contact_m2kw".into(), ParamValue::Float(1.2e-4));
    e_params.insert("wall_temp_k".into(), ParamValue::Float(1180.0));
    let mut r_params = BTreeMap::new();
    r_params.insert("emissivity".into(), ParamValue::Float(0.85));
    let mut s_params = BTreeMap::new();
    s_params.insert("activation_ea_kj".into(), ParamValue::Float(84.0));

    vec![
        ActivePhysicsBlock {
            module_id: "Viscous".into(),
            display_name: "Fluid Flow · k-omega SST".into(),
            ui_category: "flow_turbulence".into(),
            variant: "k-omega SST".into(),
            expanded: true,
            values: v_params,
        },
        ActivePhysicsBlock {
            module_id: "Energy".into(),
            display_name: "Multi-Region CHT · Anisotropic".into(),
            ui_category: "thermal".into(),
            variant: "sensibleEnthalpy".into(),
            expanded: false,
            values: e_params,
        },
        ActivePhysicsBlock {
            module_id: "Radiation".into(),
            display_name: "Thermal Radiation · fvDOM S8".into(),
            ui_category: "radiation".into(),
            variant: "fvDOM S8".into(),
            expanded: false,
            values: r_params,
        },
        ActivePhysicsBlock {
            module_id: "Species".into(),
            display_name: "Species Chemistry · Arrhenius".into(),
            ui_category: "reactions".into(),
            variant: "Arrhenius 1-Step".into(),
            expanded: false,
            values: s_params,
        },
    ]
}

impl Default for CockpitState {
    fn default() -> Self {
        let surface = build_demo_turbine_blade();
        let patches = build_patches_from_surface(&surface);
        let spatial_rules = SpatialRuleStore::from_surface(&surface);
        let mut gizmos = ActorGizmoState::default();
        gizmos.fit_to_aabb(surface.aabb_min, surface.aabb_max);
        let materials = load_materials_db();
        let selected_fluid_material = materials
            .iter()
            .find(|m| m.name == "Air")
            .or_else(|| materials.iter().find(|m| m.is_fluid()))
            .map(|m| m.name.clone())
            .unwrap_or_else(|| "Air".into());
        let selected_solid_material = materials
            .iter()
            .find(|m| m.is_solid())
            .map(|m| m.name.clone())
            .unwrap_or_else(|| "Steel_1.4301".into());
        let schema_catalog = physics_catalog::build_fallback_schemas();
        let mut active_blocks = seed_default_physics_blocks();
        for b in &mut active_blocks {
            physics_catalog::hydrate_block_defaults(b);
        }
        let revisions = RevisionClock::default();
        let post = PostState::from_surface(&surface);
        let solve = SolveState::from_surface(&surface);
        let compare = CompareState::from_surface(&surface);
        let mut graph = WorkflowGraphState::default();
        graph.sync_from_cockpit(
            &surface.name,
            surface.open_edge_count,
            revisions.mesh(),
            &active_blocks,
            spatial_rules.overlaps.len(),
        );

        let mut setup_tree = setup_tree::SetupTreeState::default();
        setup_tree.sync_patch_bcs(&patches);
        let mut material_studio = material_studio::MaterialStudioState::default();
        material_studio.hydrate_from_entries(&materials);

        Self {
            tab: WorkspaceTab::Setup,
            zen_mode: false,
            shading: ShadingMode::MatCapEdges,
            show_grid: true,
            show_open_edge_warnings: true,
            overlay_mode: OverlayMode::Pins,
            show_flow_arrows: false,
            show_right_panel: false,
            show_graph_drawer: false,
            show_log_drawer: false,
            command_palette_open: false,
            command_palette_query: String::new(),
            config_modal_module_id: None,
            howto_open: false,
            import_unit: "mm".into(),
            import_cad_requested: false,

            backend_status: BackendStatus::Connecting,
            backend: BackendSessionState::default(),
            hello: None,
            schema_catalog,
            active_blocks,
            revisions,

            materials,
            selected_fluid_material,
            selected_solid_material,

            surface,
            surface_dirty: true,
            viewport_dirty: true,
            previz_dirty: true,
            face_style_dirty: true,
            sci_lut_dirty: true,
            sci_field_dirty: true,
            custom_field_upload_pending: false,
            patches,
            selected_patch: None,
            hovered_patch: None,
            focused_rule_id: None,

            spatial_rules,
            setup_tree,
            material_studio,
            gizmos,
            graph,
            post,
            solve,
            compare,

            adapter_name: "wgpu".into(),
            last_status_msg: "Ready - demo blade loaded".into(),
            ui_theme: crate::ui::theme::CockpitThemeId::default(),
            theme_dirty: false,
            cursor_world_pos: None,
            toasts: Vec::new(),
            undo_stack: Vec::new(),
            redo_stack: Vec::new(),
        }
    }
}

impl CockpitState {
    /// Applies the Workspace-Layout-Matrix from `DESIGN_REFERENCE.md` §7.2.
    pub fn set_tab(&mut self, tab: WorkspaceTab) {
        self.tab = tab;
        self.zen_mode = matches!(tab, WorkspaceTab::Compare);
        match tab {
            WorkspaceTab::Setup => {
                self.show_right_panel = false;
                self.show_graph_drawer = false;
                if self.shading == ShadingMode::UnlitScientific {
                    self.shading = ShadingMode::MatCapEdges;
                }
            }
            WorkspaceTab::Solve => {
                self.show_graph_drawer = false;
                self.show_right_panel = true;
                self.show_flow_arrows = false;
                self.shading = ShadingMode::UnlitScientific;
                self.post.active_field = ScalarFieldId::Skewness;
                self.post.colormap = ColormapId::Ampel;
                self.post.flat_per_cell = true;
                self.post.discrete_bands = 10;
                self.post.section_plane.enabled = false;
                self.post.line_probe.enabled = false;
                self.post.rebuild_field_buffers(&self.surface);
                self.sci_lut_dirty = true;
                self.sci_field_dirty = true;
                if !matches!(
                    self.setup_tree.selected,
                    setup_tree::TreeNodeId::SolMethods
                        | setup_tree::TreeNodeId::SolControls
                        | setup_tree::TreeNodeId::SolReportDefs
                        | setup_tree::TreeNodeId::SolMonitors
                        | setup_tree::TreeNodeId::SolCellRegisters
                        | setup_tree::TreeNodeId::SolInit
                        | setup_tree::TreeNodeId::SolActivities
                        | setup_tree::TreeNodeId::SolRun
                ) {
                    self.setup_tree.selected = setup_tree::TreeNodeId::SolRun;
                }
            }
            WorkspaceTab::Post => {
                self.show_graph_drawer = false;
                self.show_right_panel = false;
                self.show_flow_arrows = false;
                self.shading = ShadingMode::UnlitScientific;
                if !self.post.has_real_field {
                    self.post.active_field = ScalarFieldId::Temperature;
                    self.post.colormap = ColormapId::Inferno;
                    self.post.flat_per_cell = false;
                    self.post.discrete_bands = 16;
                    self.post.rebuild_field_buffers(&self.surface);
                    self.sci_field_dirty = true;
                }
                self.post.section_plane.enabled = true;
                self.post.line_probe.enabled = false;
                self.sci_lut_dirty = true;
            }
            WorkspaceTab::Compare => {
                self.show_graph_drawer = false;
                self.show_right_panel = false;
                self.show_flow_arrows = false;
                self.shading = ShadingMode::UnlitScientific;
                self.post.colormap = ColormapId::MorelandCoolWarm;
                self.post.zero_lock = true;
                self.post.discrete_bands = 16;
                self.post.flat_per_cell = false;
                self.post.show_iso_lines = true;
                self.post.section_plane.enabled = false;
                self.post.line_probe.enabled = false;
                self.post.min_val = -self.compare.delta_max_k;
                self.post.max_val = self.compare.delta_max_k;
                self.post.vertex_scalars = self.compare.delta_vert_scalars.clone();
                self.post.cell_scalars = self.compare.delta_cell_scalars.clone();
                self.sci_lut_dirty = true;
                self.custom_field_upload_pending = true;
            }
            WorkspaceTab::ParamOpt => {
                self.show_right_panel = false;
                self.show_graph_drawer = true;
                self.shading = ShadingMode::XRay;
                self.show_flow_arrows = true;
                self.sync_graph();
            }
        }
        self.previz_dirty = true;
        self.viewport_dirty = true;
    }

    pub fn sync_graph(&mut self) {
        self.graph.sync_from_cockpit(
            &self.surface.name,
            self.surface.open_edge_count,
            self.revisions.mesh(),
            &self.active_blocks,
            self.spatial_rules.overlaps.len(),
        );
    }

    pub fn set_surface(&mut self, surface: SurfaceRenderData) {
        self.patches = build_patches_from_surface(&surface);
        self.setup_tree.sync_patch_bcs(&self.patches);
        self.spatial_rules = SpatialRuleStore::from_surface(&surface);
        self.post = PostState::from_surface(&surface);
        self.solve = SolveState::from_surface(&surface);
        self.compare = CompareState::from_surface(&surface);
        self.gizmos.fit_to_aabb(surface.aabb_min, surface.aabb_max);
        self.surface = surface;
        self.selected_patch = None;
        self.hovered_patch = None;
        self.focused_rule_id = None;
        self.revisions.bump_geometry();
        self.surface_dirty = true;
        self.face_style_dirty = true;
        self.sci_lut_dirty = true;
        self.sci_field_dirty = true;
        self.previz_dirty = true;
        self.viewport_dirty = true;
        self.sync_graph();
    }

    /// Re-applies patch visibility flags from `self.patches` onto `spatial_rules.face_styles`.
    pub fn apply_patch_visibility_to_styles(&mut self) {
        let hidden: Vec<u32> = self
            .patches
            .iter()
            .filter(|p| !p.visible)
            .map(|p| p.id)
            .collect();
        self.spatial_rules.apply_hidden_patch_mask(&hidden);
    }

    pub fn install_schema(&mut self, schemas: Vec<ModuleSchema>) {
        // Merge incoming backend schemas with fallback Ansys catalog so constants stay populated.
        let mut merged = schemas;
        for fb in physics_catalog::build_fallback_schemas() {
            if let Some(ex) = merged.iter_mut().find(|s| s.module_id == fb.module_id) {
                for (k, v) in fb.parameters {
                    ex.parameters.entry(k).or_insert(v);
                }
                if ex.variants.is_empty() && !fb.variants.is_empty() {
                    ex.variants = fb.variants;
                }
                if ex.default_variant.is_empty() {
                    ex.default_variant = fb.default_variant;
                }
                if ex.description.is_empty() {
                    ex.description = fb.description;
                }
            } else {
                merged.push(fb);
            }
        }
        self.schema_catalog = merged;
        for block in &mut self.active_blocks {
            if let Some(sc) = self.schema_catalog.iter().find(|s| s.module_id == block.module_id) {
                let fresh = ActivePhysicsBlock::from_schema(sc);
                for (k, v) in fresh.values {
                    block.values.entry(k).or_insert(v);
                }
            }
            physics_catalog::hydrate_block_defaults(block);
        }
        self.sync_graph();
    }

    pub fn add_block_by_id(&mut self, module_id: &str) {
        if self.active_blocks.iter().any(|b| b.module_id == module_id) {
            return;
        }
        if let Some(schema) = self
            .schema_catalog
            .iter()
            .find(|m| m.module_id == module_id)
            .cloned()
        {
            let mut block = ActivePhysicsBlock::from_schema(&schema);
            physics_catalog::hydrate_block_defaults(&mut block);
            self.active_blocks.push(block);
            self.undo_stack
                .push(UndoAction::AddBlock(module_id.to_string()));
            self.redo_stack.clear();
            self.sync_graph();
            self.previz_dirty = true;
            self.viewport_dirty = true;
        }
    }

    pub fn remove_block_by_id(&mut self, module_id: &str) {
        if let Some(idx) = self
            .active_blocks
            .iter()
            .position(|b| b.module_id == module_id)
        {
            let removed = self.active_blocks.remove(idx);
            self.undo_stack.push(UndoAction::RemoveBlock(removed));
            self.redo_stack.clear();
            self.sync_graph();
            self.previz_dirty = true;
            self.viewport_dirty = true;
        }
    }

    pub fn select_patch(&mut self, next: Option<u32>) {
        if self.selected_patch != next {
            let prev = self.selected_patch;
            self.selected_patch = next;
            if let Some(pid) = next {
                self.spatial_rules.propose_from_patch(pid);
                if self.tab == WorkspaceTab::Setup {
                    self.setup_tree.selected = setup_tree::TreeNodeId::PatchBc(pid);
                    self.setup_tree.pending_scroll_to_selected = true;
                }
            } else {
                self.spatial_rules.proposed = None;
            }
            self.undo_stack.push(UndoAction::SelectPatch { prev, next });
            self.redo_stack.clear();
            self.viewport_dirty = true;
        }
    }

    pub fn reset_all_to_defaults(&mut self) {
        for block in &mut self.active_blocks {
            physics_catalog::reset_block_defaults(block);
        }
        self.backend.reset_mesh_defaults();
        self.backend.reset_solver_defaults();
        self.solve = SolveState::from_surface(&self.surface);
        self.sync_graph();
        self.previz_dirty = true;
        self.viewport_dirty = true;
        self.last_status_msg =
            "All physics, mesh, and solver settings reset to defaults".into();
    }

    pub fn undo(&mut self) {
        if let Some(act) = self.undo_stack.pop() {
            match act {
                UndoAction::AddBlock(id) => {
                    if let Some(idx) = self.active_blocks.iter().position(|b| b.module_id == id) {
                        let b = self.active_blocks.remove(idx);
                        self.redo_stack.push(UndoAction::RemoveBlock(b));
                        self.sync_graph();
                    }
                }
                UndoAction::RemoveBlock(b) => {
                    let id = b.module_id.clone();
                    self.active_blocks.push(b);
                    self.redo_stack.push(UndoAction::AddBlock(id));
                    self.sync_graph();
                }
                UndoAction::SelectPatch { prev, next } => {
                    self.selected_patch = prev;
                    self.redo_stack
                        .push(UndoAction::SelectPatch { prev: next, next: prev });
                    self.viewport_dirty = true;
                }
            }
        }
    }

    pub fn redo(&mut self) {
        if let Some(act) = self.redo_stack.pop() {
            match act {
                UndoAction::AddBlock(id) => {
                    if let Some(idx) = self.active_blocks.iter().position(|b| b.module_id == id) {
                        let b = self.active_blocks.remove(idx);
                        self.undo_stack.push(UndoAction::RemoveBlock(b));
                        self.sync_graph();
                    }
                }
                UndoAction::RemoveBlock(b) => {
                    let id = b.module_id.clone();
                    self.active_blocks.push(b);
                    self.undo_stack.push(UndoAction::AddBlock(id));
                    self.sync_graph();
                }
                UndoAction::SelectPatch { prev, next } => {
                    self.selected_patch = prev;
                    self.undo_stack
                        .push(UndoAction::SelectPatch { prev: next, next: prev });
                    self.viewport_dirty = true;
                }
            }
        }
    }
}

fn build_patches_from_surface(surf: &SurfaceRenderData) -> Vec<PatchEntry> {
    let mut counts = vec![0usize; surf.patch_names.len().max(1)];
    for &g in &surf.tri_group_id {
        let idx = g as usize;
        if idx >= counts.len() {
            counts.resize(idx + 1, 0);
        }
        counts[idx] += 1;
    }
    counts
        .into_iter()
        .enumerate()
        .map(|(i, cnt)| {
            let name = surf
                .patch_names
                .get(i)
                .cloned()
                .unwrap_or_else(|| format!("Patch_{:02}", i));
            let lower = name.to_ascii_lowercase();
            let bc_type = if lower.contains("inlet") {
                "Velocity Inlet"
            } else if lower.contains("outlet") {
                "Pressure Outlet"
            } else if lower.contains("sym") {
                "Symmetry"
            } else {
                "No-Slip Wall"
            };
            PatchEntry {
                id: i as u32,
                name,
                bc_type: bc_type.into(),
                visible: true,
                triangle_count: cnt,
            }
        })
        .collect()
}
