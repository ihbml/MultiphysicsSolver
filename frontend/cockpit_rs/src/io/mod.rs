pub mod binary_buffers;
pub mod field_buffer;
pub mod foam_adapter;
pub mod materials;
pub mod project;
pub mod project_v5;
pub mod report_export;
pub mod shm_consumer;

pub use binary_buffers::{
    build_demo_turbine_blade, extract_crease_and_boundary_edges, pack_cfdgeo01, pack_cfdmsh02,
    parse_cfdgeo01, parse_cfdmsh02, BufferError, CfdGeo01Owned, CfdMsh02Owned, EdgeKind,
    EdgeSegment, SurfaceRenderData, HEADER_SIZE, MAGIC_CFDGEO01, MAGIC_CFDMSH02,
};
pub use field_buffer::{parse_cfdfld01, CfdFld01Owned, CFDFLD01_HEADER_SIZE, MAGIC_CFDFLD01};
pub use foam_adapter::{foam_mesh_to_surface, open_shm_ring};
pub use materials::{load_materials_db, MaterialEntry};
pub use project::{ProjectFieldPreset, ProjectIntent, ProjectMeshConfig, ProjectRefinementZone};
pub use project_v5::{
    ProjectCellZone, ProjectDesignPoint, ProjectInitConfig, ProjectParamBinding, ProjectPatchBc,
    ProjectReportDef,
};
pub use report_export::{
    encode_base64, export_engineering_report_html, export_engineering_report_md, export_probe_csv,
    export_residuals_csv, render_svg_curve_plot, ReportConfig, ReportSnapshot,
};
pub use shm_consumer::{ShmConsumer, ShmResiduals, ShmSnapshot};
