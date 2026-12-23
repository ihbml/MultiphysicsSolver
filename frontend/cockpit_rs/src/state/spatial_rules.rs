//! Topology-independent spatial boundary-rule synthesis, overlap detection,
//! and per-triangle GPU highlight style generation for `SurfaceRenderData`.

use std::collections::BTreeMap;

use glam::{DVec3, Vec2, Vec3};
use serde::{Deserialize, Serialize};

use crate::io::SurfaceRenderData;

/// GPU face-style codes written into `SpatialRuleStore::face_styles`.
pub const FACE_STYLE_DEFAULT: u32 = 0;
pub const FACE_STYLE_ACTIVE_RULE: u32 = 1; // #004AFD Electric Blue
pub const FACE_STYLE_OVERLAP: u32 = 2; // #EF233C Crimson Red
pub const FACE_STYLE_CHT_THERMAL: u32 = 3; // #FEC40B Amber Gold
pub const FACE_STYLE_HIDDEN_BIT: u32 = 0x8000_0000;

mod vec2_serde {
    use glam::Vec2;
    use serde::{Deserialize, Deserializer, Serialize, Serializer};

    pub fn serialize<S: Serializer>(v: &Vec2, s: S) -> Result<S::Ok, S::Error> {
        [v.x, v.y].serialize(s)
    }
    pub fn deserialize<'de, D: Deserializer<'de>>(d: D) -> Result<Vec2, D::Error> {
        let [x, y] = <[f32; 2]>::deserialize(d)?;
        Ok(Vec2::new(x, y))
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum Axis { X, Y, Z }

impl Axis {
    pub fn index(self) -> usize {
        match self { Axis::X => 0, Axis::Y => 1, Axis::Z => 2 }
    }
    pub fn component(self, v: Vec3) -> f32 { v[self.index()] }
    pub fn name(self) -> &'static str {
        match self { Axis::X => "x", Axis::Y => "y", Axis::Z => "z" }
    }
}

#[derive(Clone, Debug)]
pub struct FaceSample {
    pub tri_idx: usize,
    pub group: u32,
    pub centroid: Vec3,
    pub normal: Vec3,
    pub area: f32,
}

#[derive(Clone, Debug)]
pub struct PatchMetrics {
    pub group: u32,
    pub name: String,
    pub centroid: DVec3,
    pub mean_normal: Vec3,
    pub area_m2: f64,
    pub tri_count: usize,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub enum Predicate {
    NormalCone { axis: Axis, threshold: f32 },
    AxisBand { axis: Axis, center: f32, tolerance: f32 },
    CylRadius { axis: Axis, #[serde(with = "vec2_serde")] origin: Vec2, range: [f32; 2] },
    BboxLimit { axis: Axis, upper: bool, limit: f32 },
    And(Vec<Predicate>),
    Or(Vec<Predicate>),
}

impl Predicate {
    pub fn matches(&self, face: &FaceSample) -> bool {
        match self {
            Predicate::NormalCone { axis, threshold } => {
                let n = axis.component(face.normal);
                if *threshold < 0.0_f32 { n <= *threshold } else { n >= *threshold }
            }
            Predicate::AxisBand { axis, center, tolerance } => {
                (axis.component(face.centroid) - center).abs() <= *tolerance
            }
            Predicate::CylRadius { axis, origin, range } => {
                let r = cyl_radius(*axis, *origin, face.centroid);
                r >= range[0] && r <= range[1]
            }
            Predicate::BboxLimit { axis, upper, limit } => {
                let v = axis.component(face.centroid);
                if *upper { v >= *limit } else { v <= *limit }
            }
            Predicate::And(parts) => parts.iter().all(|p| p.matches(face)),
            Predicate::Or(parts) => parts.iter().any(|p| p.matches(face)),
        }
    }

    pub fn to_rhai(&self) -> String {
        match self {
            Predicate::NormalCone { axis, threshold } => {
                if *threshold < 0.0_f32 {
                    format!("normal.{} < -{:.3}", axis.name(), threshold.abs())
                } else {
                    format!("normal.{} > {:.3}", axis.name(), threshold)
                }
            }
            Predicate::AxisBand { axis, center, tolerance } => {
                format!("abs({} - {:.5}) < {:.5}", axis.name(), center, tolerance)
            }
            Predicate::CylRadius { axis, origin, range } => {
                let plane = match axis { Axis::X => "yz", Axis::Y => "xz", Axis::Z => "xy" };
                format!(
                    "cyl_radius_{plane}({:.4}, {:.4}) in [{:.5}, {:.5}]",
                    origin.x, origin.y, range[0], range[1]
                )
            }
            Predicate::BboxLimit { axis, upper, limit } => {
                format!("{} {} {:.5}", axis.name(), if *upper { ">=" } else { "<=" }, limit)
            }
            Predicate::And(parts) => parts
                .iter()
                .map(|p| match p {
                    Predicate::Or(_) if parts.len() > 1 => format!("({})", p.to_rhai()),
                    _ => p.to_rhai(),
                })
                .collect::<Vec<_>>()
                .join(" and "),
            Predicate::Or(parts) => parts.iter().map(Predicate::to_rhai).collect::<Vec<_>>().join(" or "),
        }
    }
}

#[derive(Clone, Debug)]
pub struct ProposedRule {
    pub source_group: u32,
    pub patch_name: String,
    pub predicate: Predicate,
    pub rhai: String,
    pub confidence: f32,
    pub matched_faces: usize,
    pub matched_area: f32,
    pub normal_cone_deg: f32,
    pub topology_independent: bool,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum BcKind { Inlet, Outlet, Wall, ChtWall, RadiationWall, Symmetry, Periodic, Porous }

impl BcKind {
    pub const ALL: [Self; 8] = [
        Self::Inlet, Self::Outlet, Self::Wall, Self::ChtWall,
        Self::RadiationWall, Self::Symmetry, Self::Periodic, Self::Porous,
    ];

    pub fn short_tag(&self) -> &'static str {
        match self {
            Self::Inlet => "IN", Self::Outlet => "OUT", Self::Wall => "WALL",
            Self::ChtWall => "CHT", Self::RadiationWall => "RAD",
            Self::Symmetry => "SYM", Self::Periodic => "PER", Self::Porous => "POR",
        }
    }

    pub fn display_name(&self) -> &'static str {
        match self {
            Self::Inlet => "Velocity Inlet", Self::Outlet => "Pressure Outlet",
            Self::Wall => "No-Slip Wall", Self::ChtWall => "CHT Coupled Wall",
            Self::RadiationWall => "Radiation Wall", Self::Symmetry => "Symmetry",
            Self::Periodic => "Periodic", Self::Porous => "Porous Interface",
        }
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct BoundaryRule {
    pub id: String,
    pub name: String,
    pub kind: BcKind,
    pub target_groups: Vec<u32>,
    pub predicate: Option<Predicate>,
    pub rhai_preview: String,
    pub enabled: bool,
    pub velocity_ms: Option<f64>,
    pub temperature_k: Option<f64>,
    pub pressure_pa: Option<f64>,
    pub heat_flux_w_m2: Option<f64>,
}

impl BoundaryRule {
    fn blank(id: String, name: String, kind: BcKind, group: u32, predicate: Option<Predicate>, rhai_preview: String) -> Self {
        Self {
            id, name, kind, target_groups: vec![group], predicate, rhai_preview, enabled: true,
            velocity_ms: None, temperature_k: None, pressure_pa: None, heat_flux_w_m2: None,
        }
    }

    fn matches_sample(&self, sample: &FaceSample) -> bool {
        self.target_groups.contains(&sample.group)
            || self.predicate.as_ref().is_some_and(|p| p.matches(sample))
    }
}

#[derive(Clone, Debug)]
pub struct OverlapConflict {
    pub face_group: u32,
    pub rule_a: String,
    pub rule_b: String,
    pub tri_count: usize,
    pub area_m2: f32,
}

#[derive(Clone, Debug)]
pub struct SmartSpatialRuleSynth {
    pub normal_cos_tolerance: f32,
    pub linear_tolerance: f32,
    pub minimum_confidence: f32,
}

impl Default for SmartSpatialRuleSynth {
    fn default() -> Self {
        Self { normal_cos_tolerance: 0.995_f32, linear_tolerance: 1.0e-3_f32, minimum_confidence: 0.90_f32 }
    }
}

impl SmartSpatialRuleSynth {
    pub fn synthesize_for_group(&self, group: u32, patch_name: &str, samples: &[FaceSample]) -> ProposedRule {
        let owned: Vec<&FaceSample> = samples.iter().filter(|f| f.group == group).collect();
        if owned.is_empty() {
            let predicate = Predicate::NormalCone { axis: Axis::Y, threshold: self.normal_cos_tolerance };
            return ProposedRule {
                source_group: group, patch_name: patch_name.to_string(), rhai: predicate.to_rhai(),
                predicate, confidence: 0.0_f32, matched_faces: 0, matched_area: 0.0_f32,
                normal_cone_deg: 0.0_f32, topology_independent: true,
            };
        }

        let (mut area_sum, mut c_sum, mut c_unw, mut n_sum) = (0.0_f64, DVec3::ZERO, DVec3::ZERO, DVec3::ZERO);
        let (mut bmin, mut bmax) = (Vec3::splat(f32::INFINITY), Vec3::splat(f32::NEG_INFINITY));
        let (mut r_min, mut r_max) = (f32::INFINITY, 0.0_f32);
        for f in &owned {
            let w = f.area.max(0.0_f32) as f64;
            let c = f.centroid.as_dvec3();
            area_sum += w;
            c_sum += c * w;
            c_unw += c;
            n_sum += f.normal.as_dvec3() * w;
            bmin = bmin.min(f.centroid);
            bmax = bmax.max(f.centroid);
            let r = cyl_radius(Axis::Y, Vec2::ZERO, f.centroid);
            r_min = r_min.min(r);
            r_max = r_max.max(r);
        }

        let centroid = if area_sum > 0.0_f64 { (c_sum / area_sum).as_vec3() } else { (c_unw / owned.len() as f64).as_vec3() };
        let mean_n64 = if n_sum.length_squared() > 1.0e-30_f64 { n_sum.normalize() } else { DVec3::Y };
        let mean_n = mean_n64.as_vec3();
        let widest_rad = owned
            .iter()
            .map(|f| mean_n64.dot(f.normal.as_dvec3()).clamp(-1.0_f64, 1.0_f64).acos())
            .fold(0.0_f64, f64::max);
        let cone_deg = widest_rad.to_degrees() as f32;
        let extent = (bmax - bmin).max(Vec3::ZERO);
        let dominant = dominant_axis(mean_n);
        let tag = patch_name.to_ascii_uppercase();
        if !r_min.is_finite() { r_min = 0.0_f32; }

        let cylindrical = tag.contains("LEADING") || tag.contains("FILLET") || tag.contains("HOLE")
            || (r_max > 0.0_f32 && (r_max - r_min) < 0.004_f32 * r_max.max(1.0_f32));
        let adaptive_cos = |deg: f32| -> f32 {
            if deg > 10.0_f32 { self.normal_cos_tolerance.min((widest_rad.cos() as f32).max(0.25_f32)) } else { self.normal_cos_tolerance }
        };

        let parts = if cylindrical {
            let r_pad = (r_max * 1.0e-4_f32).max(1.0e-6_f32);
            vec![
                Predicate::CylRadius { axis: Axis::Y, origin: Vec2::ZERO, range: [(r_min - r_pad).max(0.0_f32), r_max + r_pad] },
                Predicate::NormalCone { axis: dominant, threshold: signed_threshold(mean_n[dominant.index()], self.normal_cos_tolerance.min(0.32_f32)) },
            ]
        } else if tag.contains("TIP") || tag.contains("HUB") || tag.contains("SHROUD") || tag.contains("ROOT") {
            vec![
                Predicate::AxisBand { axis: Axis::Y, center: centroid.y, tolerance: self.linear_tolerance.max(extent.y * 0.5_f32 + 1.0e-6_f32) },
                Predicate::NormalCone { axis: Axis::Y, threshold: signed_threshold(mean_n.y, adaptive_cos(cone_deg)) },
            ]
        } else if tag.contains("TRAILING") {
            let pad = (extent.x * 0.05_f32).max(1.0e-5_f32);
            vec![
                Predicate::NormalCone { axis: Axis::X, threshold: signed_threshold(mean_n.x, self.normal_cos_tolerance.min(0.32_f32)) },
                Predicate::BboxLimit { axis: Axis::X, upper: true, limit: bmin.x - pad },
            ]
        } else {
            let span_axis = if dominant == Axis::Y { Axis::X } else { Axis::Y };
            let span_ext = extent[span_axis.index()];
            let span_tol = if cone_deg > 10.0_f32 { (0.002_f32).max(span_ext * 0.55_f32) } else { (0.002_f32).max(span_ext * 0.02_f32) };
            vec![
                Predicate::NormalCone { axis: dominant, threshold: signed_threshold(mean_n[dominant.index()], adaptive_cos(cone_deg)) },
                Predicate::AxisBand { axis: span_axis, center: span_axis.component(centroid), tolerance: span_tol },
            ]
        };

        let predicate = Predicate::And(parts);
        let (mut matched_faces, mut matched_area64) = (0usize, 0.0_f64);
        for f in &owned {
            if predicate.matches(f) {
                matched_faces += 1;
                matched_area64 += f.area.max(0.0_f32) as f64;
            }
        }
        let match_ratio = matched_faces as f32 / owned.len() as f32;
        let cone_factor = (1.0_f32 - (cone_deg / 180.0_f32)).clamp(0.0_f32, 1.0_f32);
        let confidence = (0.55_f32 * match_ratio + 0.45_f32 * cone_factor).clamp(0.0_f32, 1.0_f32) * 100.0_f32;

        ProposedRule {
            source_group: group, patch_name: patch_name.to_string(), rhai: predicate.to_rhai(),
            predicate, confidence, matched_faces, matched_area: matched_area64 as f32,
            normal_cone_deg: cone_deg, topology_independent: true,
        }
    }
}

#[derive(Clone, Debug, Default)]
pub struct SpatialRuleStore {
    pub rules: Vec<BoundaryRule>,
    pub proposed: Option<ProposedRule>,
    pub overlaps: Vec<OverlapConflict>,
    pub face_styles: Vec<u32>,
    pub patch_metrics: Vec<PatchMetrics>,
    pub face_samples: Vec<FaceSample>,
    pub custom_dsl_text: String,
    pub custom_dsl_error: Option<String>,
    pub custom_dsl_matches: usize,
}

impl SpatialRuleStore {
    pub fn from_surface(surf: &SurfaceRenderData) -> Self {
        let (face_samples, patch_metrics) = extract_surface_topology(surf);
        let synth = SmartSpatialRuleSynth::default();
        let (mut rules, mut inlet_seq, mut outlet_seq) = (Vec::new(), 0u32, 0u32);

        for pm in &patch_metrics {
            let lower = pm.name.to_ascii_lowercase();
            let preview = synth.synthesize_for_group(pm.group, &pm.name, &face_samples).rhai;
            let rule = if lower.contains("inlet") {
                inlet_seq += 1;
                let mut r = BoundaryRule::blank(format!("inlet_{}", pm.group), format!("Inlet_{inlet_seq:02}"), BcKind::Inlet, pm.group, None, preview);
                r.velocity_ms = Some(45.0_f64);
                r.temperature_k = Some(850.0_f64);
                Some(r)
            } else if lower.contains("outlet") {
                outlet_seq += 1;
                let mut r = BoundaryRule::blank(format!("outlet_{}", pm.group), format!("Outlet_{outlet_seq:02}"), BcKind::Outlet, pm.group, None, preview);
                r.pressure_pa = Some(101325.0_f64);
                Some(r)
            } else if lower.contains("blade_wall") || (lower.contains("wall") && !lower.contains("root")) {
                let mut r = BoundaryRule::blank(format!("cht_wall_{}", pm.group), "CHT_Blade_Wall".to_string(), BcKind::ChtWall, pm.group, None, preview);
                r.temperature_k = Some(1180.0_f64);
                r.heat_flux_w_m2 = Some(42000.0_f64);
                Some(r)
            } else if lower.contains("root") {
                Some(BoundaryRule::blank(format!("root_wall_{}", pm.group), "Root_Wall".to_string(), BcKind::Wall, pm.group, None, preview))
            } else {
                None
            };
            if let Some(r) = rule { rules.push(r); }
        }

        let mut store = Self {
            rules,
            proposed: None,
            overlaps: Vec::new(),
            face_styles: Vec::new(),
            patch_metrics,
            face_samples,
            custom_dsl_text: String::new(),
            custom_dsl_error: None,
            custom_dsl_matches: 0,
        };
        store.recompute_styles(None);
        store
    }

    pub fn recompute_styles(&mut self, focused_rule_id: Option<&str>) {
        let enabled: Vec<&BoundaryRule> = self.rules.iter().filter(|r| r.enabled).collect();
        let (mut bmin, mut bmax) = (Vec3::splat(f32::INFINITY), Vec3::splat(f32::NEG_INFINITY));
        for s in &self.face_samples {
            bmin = bmin.min(s.centroid);
            bmax = bmax.max(s.centroid);
        }
        let dsl_compiled: Vec<Option<crate::state::rule_dsl::CompiledRule>> = enabled
            .iter()
            .map(|r| {
                if r.id.starts_with("dsl_") && r.target_groups.is_empty() && r.predicate.is_none() {
                    crate::state::rule_dsl::CompiledRule::compile(&r.rhai_preview).ok()
                } else {
                    None
                }
            })
            .collect();
        self.face_styles.clear();
        self.face_styles.resize(self.face_samples.len(), FACE_STYLE_DEFAULT);
        let mut conflicts: BTreeMap<u32, ConflictAccum> = BTreeMap::new();
        let mut matched: Vec<usize> = Vec::with_capacity(enabled.len());

        for (idx, sample) in self.face_samples.iter().enumerate() {
            matched.clear();
            let tag = self
                .patch_metrics
                .iter()
                .find(|m| m.group == sample.group)
                .map(|m| m.name.as_str())
                .unwrap_or("");
            for (r_idx, rule) in enabled.iter().enumerate() {
                let hit = if let Some(compiled) = &dsl_compiled[r_idx] {
                    compiled
                        .matches_face(sample.centroid, sample.normal, tag, sample.area, bmin, bmax)
                        .unwrap_or(false)
                } else {
                    rule.matches_sample(sample)
                };
                if hit {
                    matched.push(r_idx);
                }
            }
            if matched.len() >= 2 {
                self.face_styles[idx] = FACE_STYLE_OVERLAP;
                let (id0, id1) = (enabled[matched[0]].id.as_str(), enabled[matched[1]].id.as_str());
                let (rule_a, rule_b) = if id0 <= id1 { (id0, id1) } else { (id1, id0) };
                let entry = conflicts.entry(sample.group).or_insert_with(|| ConflictAccum {
                    rule_a: rule_a.to_string(), rule_b: rule_b.to_string(), tri_count: 0, area_m2: 0.0_f64,
                });
                entry.tri_count += 1;
                entry.area_m2 += sample.area.max(0.0_f32) as f64;
            } else if matched.len() == 1 {
                let rule = enabled[matched[0]];
                if focused_rule_id == Some(rule.id.as_str()) {
                    self.face_styles[idx] = FACE_STYLE_ACTIVE_RULE;
                } else if matches!(rule.kind, BcKind::ChtWall | BcKind::RadiationWall) {
                    self.face_styles[idx] = FACE_STYLE_CHT_THERMAL;
                }
            }
        }

        self.overlaps = conflicts
            .into_iter()
            .map(|(face_group, acc)| OverlapConflict {
                face_group, rule_a: acc.rule_a, rule_b: acc.rule_b,
                tri_count: acc.tri_count, area_m2: acc.area_m2 as f32,
            })
            .collect();

        // Live preview highlight for valid custom DSL expression (`CAEVisOpus55Max.txt` rules/dsl.rs)
        self.custom_dsl_error = None;
        self.custom_dsl_matches = 0;
        let trimmed = self.custom_dsl_text.trim();
        if !trimmed.is_empty() && !self.face_samples.is_empty() {
            match crate::state::rule_dsl::CompiledRule::compile(trimmed) {
                Ok(compiled) => {
                    let (mut bmin, mut bmax) = (Vec3::splat(f32::INFINITY), Vec3::splat(f32::NEG_INFINITY));
                    for s in &self.face_samples {
                        bmin = bmin.min(s.centroid);
                        bmax = bmax.max(s.centroid);
                    }
                    let mut count = 0usize;
                    for (idx, s) in self.face_samples.iter().enumerate() {
                        let tag = self
                            .patch_metrics
                            .iter()
                            .find(|m| m.group == s.group)
                            .map(|m| m.name.as_str())
                            .unwrap_or("");
                        match compiled.matches_face(s.centroid, s.normal, tag, s.area, bmin, bmax) {
                            Ok(true) => {
                                count += 1;
                                if self.face_styles[idx] != FACE_STYLE_OVERLAP {
                                    self.face_styles[idx] = FACE_STYLE_ACTIVE_RULE;
                                }
                            }
                            Ok(false) => {}
                            Err(e) => {
                                self.custom_dsl_error = Some(e.to_string());
                                break;
                            }
                        }
                    }
                    self.custom_dsl_matches = count;
                }
                Err(e) => {
                    self.custom_dsl_error = Some(e.to_string());
                }
            }
        }
    }

    pub fn commit_custom_dsl(&mut self, name: String, kind: BcKind) -> Option<String> {
        let src = self.custom_dsl_text.trim().to_string();
        if src.is_empty() || crate::state::rule_dsl::CompiledRule::compile(&src).is_err() {
            return None;
        }
        let mut seq = self.rules.len() + 1;
        let id = loop {
            let candidate = format!("dsl_{seq}");
            if self.rules.iter().all(|r| r.id != candidate) { break candidate; }
            seq += 1;
        };
        self.rules.push(BoundaryRule::blank(id.clone(), name, kind, 0, None, src));
        if let Some(last) = self.rules.last_mut() {
            last.target_groups.clear();
        }
        self.custom_dsl_text.clear();
        self.recompute_styles(Some(&id));
        Some(id)
    }

    pub fn propose_from_patch(&mut self, group: u32) {
        let patch_name = self.patch_metrics.iter().find(|m| m.group == group)
            .map(|m| m.name.clone()).unwrap_or_else(|| format!("Patch_{group:02}"));
        self.proposed = Some(SmartSpatialRuleSynth::default().synthesize_for_group(group, &patch_name, &self.face_samples));
    }

    pub fn commit_proposed(&mut self, name: String, kind: BcKind) -> Option<String> {
        let p = self.proposed.take()?;
        let mut seq = self.rules.len() + 1;
        let id = loop {
            let candidate = format!("rule_{}_{}", p.source_group, seq);
            if self.rules.iter().all(|r| r.id != candidate) { break candidate; }
            seq += 1;
        };
        self.rules.push(BoundaryRule::blank(id.clone(), name, kind, p.source_group, Some(p.predicate), p.rhai));
        self.recompute_styles(Some(&id));
        Some(id)
    }

    pub fn add_demo_overlap_conflict(&mut self) -> Option<String> {
        let target = self.rules.iter().find(|r| r.enabled && r.kind == BcKind::ChtWall && !r.target_groups.is_empty())
            .or_else(|| self.rules.iter().find(|r| r.enabled && r.kind == BcKind::Inlet && !r.target_groups.is_empty()))
            .or_else(|| self.rules.iter().find(|r| r.enabled && !r.target_groups.is_empty()))?;
        let group = target.target_groups[0];
        let kind = if target.kind == BcKind::Wall { BcKind::ChtWall } else { BcKind::Wall };
        let mut seq = 1u32;
        let (id, name) = loop {
            let (cid, cname) = (format!("conflict_probe_{seq}"), format!("Conflict_Probe_{seq}"));
            if self.rules.iter().all(|r| r.id != cid && r.name != cname) { break (cid, cname); }
            seq += 1;
        };
        self.rules.push(BoundaryRule::blank(id.clone(), name, kind, group, None, format!("group == {group}")));
        self.recompute_styles(None);
        Some(id)
    }

    pub fn remove_rule(&mut self, id: &str) {
        self.rules.retain(|r| r.id != id);
        self.recompute_styles(None);
    }

    pub fn rule_for_group(&self, group: u32) -> Option<&BoundaryRule> {
        self.rules.iter().find(|r| r.enabled && r.target_groups.contains(&group))
    }

    pub fn group_has_conflict(&self, group: u32) -> bool {
        self.overlaps.iter().any(|o| o.face_group == group)
    }

    pub fn apply_hidden_patch_mask(&mut self, hidden_groups: &[u32]) {
        for style in &mut self.face_styles {
            *style &= !FACE_STYLE_HIDDEN_BIT;
        }
        for (idx, sample) in self.face_samples.iter().enumerate() {
            if hidden_groups.contains(&sample.group) && idx < self.face_styles.len() {
                self.face_styles[idx] |= FACE_STYLE_HIDDEN_BIT;
            }
        }
    }
}

/// Extracts per-triangle `FaceSample`s and per-patch `PatchMetrics` from
/// `SurfaceRenderData`, computing areas and normals in `f64` for micro-scale stability.
pub fn extract_surface_topology(surf: &SurfaceRenderData) -> (Vec<FaceSample>, Vec<PatchMetrics>) {
    let mut samples = Vec::with_capacity(surf.indices.len() / 3);
    let mut groups: BTreeMap<u32, GroupAccum> = BTreeMap::new();
    for idx in 0..surf.patch_names.len() { groups.entry(idx as u32).or_default(); }

    let (pos_len, norm_len) = (surf.positions_f64.len(), surf.normals_f32.len());
    for (tri_idx, tri) in surf.indices.chunks_exact(3).enumerate() {
        let (i0, i1, i2) = (tri[0] as usize, tri[1] as usize, tri[2] as usize);
        if i0 >= pos_len || i1 >= pos_len || i2 >= pos_len { continue; }
        let group = surf.tri_group_id.get(tri_idx).copied().unwrap_or(0);
        let (p0, p1, p2) = (DVec3::from(surf.positions_f64[i0]), DVec3::from(surf.positions_f64[i1]), DVec3::from(surf.positions_f64[i2]));
        let c64 = (p0 + p1 + p2) * (1.0_f64 / 3.0_f64);
        let cross = (p1 - p0).cross(p2 - p0);
        let cross_len = cross.length();
        let area64 = 0.5_f64 * cross_len;
        let n64 = if cross_len > 1.0e-24_f64 {
            cross / cross_len
        } else if i0 < norm_len && i1 < norm_len && i2 < norm_len {
            let vn = Vec3::from(surf.normals_f32[i0]).as_dvec3()
                + Vec3::from(surf.normals_f32[i1]).as_dvec3()
                + Vec3::from(surf.normals_f32[i2]).as_dvec3();
            if vn.length_squared() > 1.0e-24_f64 { vn.normalize() } else { DVec3::Y }
        } else {
            DVec3::Y
        };

        let acc = groups.entry(group).or_default();
        acc.centroid_sum += c64 * area64;
        acc.centroid_unweighted += c64;
        acc.normal_sum += n64 * area64;
        acc.area_sum += area64;
        acc.tri_count += 1;
        samples.push(FaceSample { tri_idx, group, centroid: c64.as_vec3(), normal: n64.as_vec3(), area: area64 as f32 });
    }

    let metrics = groups.into_iter().map(|(group, acc)| {
        let name = surf.patch_names.get(group as usize).cloned().unwrap_or_else(|| format!("Patch_{group:02}"));
        let centroid = if acc.area_sum > 0.0_f64 {
            acc.centroid_sum / acc.area_sum
        } else if acc.tri_count > 0 {
            acc.centroid_unweighted / (acc.tri_count as f64)
        } else {
            DVec3::ZERO
        };
        let mean_normal = if acc.normal_sum.length_squared() > 1.0e-30_f64 { acc.normal_sum.normalize().as_vec3() } else { Vec3::Y };
        PatchMetrics { group, name, centroid, mean_normal, area_m2: acc.area_sum, tri_count: acc.tri_count }
    }).collect();

    (samples, metrics)
}

#[derive(Default)]
struct GroupAccum { centroid_sum: DVec3, centroid_unweighted: DVec3, normal_sum: DVec3, area_sum: f64, tri_count: usize }
struct ConflictAccum { rule_a: String, rule_b: String, tri_count: usize, area_m2: f64 }

fn cyl_radius(axis: Axis, origin: Vec2, p: Vec3) -> f32 {
    let (u, v) = match axis { Axis::X => (p.y, p.z), Axis::Y => (p.x, p.z), Axis::Z => (p.x, p.y) };
    let (du, dv) = (u - origin.x, v - origin.y);
    (du * du + dv * dv).sqrt()
}

fn dominant_axis(n: Vec3) -> Axis {
    let a = n.abs();
    if a.x >= a.y && a.x >= a.z { Axis::X } else if a.y >= a.z { Axis::Y } else { Axis::Z }
}

fn signed_threshold(component: f32, magnitude: f32) -> f32 {
    if component < 0.0_f32 { -magnitude } else { magnitude }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::io::build_demo_turbine_blade;

    #[test]
    fn synthesizes_topology_independent_predicate_on_demo_blade() {
        let blade = build_demo_turbine_blade();
        let mut store = SpatialRuleStore::from_surface(&blade);

        store.propose_from_patch(1); // Leading_Edge_Inlet
        let le = store.proposed.as_ref().expect("leading-edge proposal");
        assert!(le.topology_independent);
        assert!(le.rhai.contains("normal."));
        assert!(le.rhai.contains("cyl_radius_xz"));
        assert!(le.matched_faces > 0 && le.matched_area > 0.0_f32 && le.confidence > 35.0_f32);

        let root_tris = blade.tri_group_id.iter().filter(|&&g| g == 3).count();
        store.propose_from_patch(3); // Root_Dovetail
        let root = store.proposed.as_ref().expect("root proposal");
        assert!(root.topology_independent && root.rhai.contains("normal.y < -"));
        assert_eq!(root.matched_faces, root_tris);
        assert!(root.normal_cone_deg < 0.5_f32 && root.confidence > 95.0_f32);

        let id = store.commit_proposed("Committed_Root".into(), BcKind::Wall).expect("commit proposal");
        let rule = store.rules.iter().find(|r| r.id == id).expect("committed rule");
        let decoded: BoundaryRule = serde_json::from_str(&serde_json::to_string(rule).unwrap()).unwrap();
        assert_eq!(decoded.id, id);

        let cyl = Predicate::CylRadius { axis: Axis::Y, origin: Vec2::new(0.01_f32, -0.02_f32), range: [0.015_f32, 0.025_f32] };
        let cyl_back: Predicate = serde_json::from_str(&serde_json::to_string(&cyl).unwrap()).unwrap();
        assert!(cyl_back.to_rhai().contains("cyl_radius_xz"));
    }

    #[test]
    fn detects_overlap_conflict_and_marks_face_style_red() {
        let blade = build_demo_turbine_blade();
        let mut store = SpatialRuleStore::from_surface(&blade);
        assert!(store.overlaps.is_empty());
        assert!(!store.face_styles.contains(&FACE_STYLE_OVERLAP));
        assert!(store.face_styles.contains(&FACE_STYLE_CHT_THERMAL));

        let probe_id = store.add_demo_overlap_conflict().expect("demo overlap conflict");
        assert!(!store.overlaps.is_empty());
        let g = store.overlaps[0].face_group;
        assert!(store.group_has_conflict(g) && store.overlaps[0].tri_count > 0 && store.overlaps[0].area_m2 > 0.0_f32);
        for (idx, sample) in store.face_samples.iter().enumerate() {
            if sample.group == g { assert_eq!(store.face_styles[idx], FACE_STYLE_OVERLAP); }
        }

        store.remove_rule(&probe_id);
        assert!(store.overlaps.is_empty());
        assert!(!store.face_styles.contains(&FACE_STYLE_OVERLAP));
    }

    #[test]
    fn apply_hidden_patch_mask_sets_and_clears_bit_preserving_styles() {
        let blade = build_demo_turbine_blade();
        let mut store = SpatialRuleStore::from_surface(&blade);
        assert!(store.face_styles.len() >= 4);
        let probe_id = store.add_demo_overlap_conflict().expect("demo overlap conflict");
        let conflict_group = store.overlaps[0].face_group;
        let cht_idx = store.face_styles.iter().position(|&s| s == FACE_STYLE_CHT_THERMAL);
        let overlap_idx = store.face_styles.iter().position(|&s| s == FACE_STYLE_OVERLAP);
        assert!(overlap_idx.is_some());
        let active_idx = store
            .face_styles
            .iter()
            .position(|&s| s == FACE_STYLE_DEFAULT)
            .expect("default face style");
        let active_group = store.face_samples[active_idx].group;
        let mut hidden = vec![conflict_group];
        if let Some(ci) = cht_idx {
            hidden.push(store.face_samples[ci].group);
        }
        store.face_styles[active_idx] = FACE_STYLE_ACTIVE_RULE;
        hidden.push(active_group);

        store.apply_hidden_patch_mask(&hidden);
        assert_eq!(store.face_styles[active_idx] & FACE_STYLE_HIDDEN_BIT, FACE_STYLE_HIDDEN_BIT);
        assert_eq!(store.face_styles[active_idx] & !FACE_STYLE_HIDDEN_BIT, FACE_STYLE_ACTIVE_RULE);
        if let Some(oi) = overlap_idx {
            assert_eq!(store.face_styles[oi] & FACE_STYLE_HIDDEN_BIT, FACE_STYLE_HIDDEN_BIT);
            assert_eq!(store.face_styles[oi] & !FACE_STYLE_HIDDEN_BIT, FACE_STYLE_OVERLAP);
        }
        if let Some(ci) = cht_idx {
            assert_eq!(store.face_styles[ci] & FACE_STYLE_HIDDEN_BIT, FACE_STYLE_HIDDEN_BIT);
            assert_eq!(store.face_styles[ci] & !FACE_STYLE_HIDDEN_BIT, FACE_STYLE_CHT_THERMAL);
        }

        store.apply_hidden_patch_mask(&[]);
        assert!(store.face_styles.iter().all(|&s| (s & FACE_STYLE_HIDDEN_BIT) == 0));
        assert_eq!(store.face_styles[active_idx], FACE_STYLE_ACTIVE_RULE);
        if let Some(oi) = overlap_idx {
            assert_eq!(store.face_styles[oi], FACE_STYLE_OVERLAP);
        }
        if let Some(ci) = cht_idx {
            assert_eq!(store.face_styles[ci], FACE_STYLE_CHT_THERMAL);
        }
        store.remove_rule(&probe_id);
    }
}
