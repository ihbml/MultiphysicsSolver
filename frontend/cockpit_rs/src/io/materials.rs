//! Material database loader backed by `resources/materials_db/*.json`.
//! Falls back to built-in SI reference entries when executed outside the repo root.

use std::path::Path;

use serde::Deserialize;

#[derive(Clone, Debug)]
pub struct MaterialEntry {
    pub name: String,
    pub category: String,
    pub density: f64,
    pub viscosity: Option<f64>,
    pub specific_heat: f64,
    pub thermal_conductivity: f64,
    pub molecular_weight: f64,
    pub prandtl_number: Option<f64>,
    pub has_nasa_poly: bool,
}

#[derive(Deserialize)]
struct RawMaterialJson {
    name: String,
    category: String,
    density: f64,
    viscosity: Option<f64>,
    specific_heat: f64,
    thermal_conductivity: f64,
    molecular_weight: f64,
    prandtl_number: Option<f64>,
    nasa_polynomials: Option<serde_json::Value>,
}

impl From<RawMaterialJson> for MaterialEntry {
    fn from(raw: RawMaterialJson) -> Self {
        Self {
            name: raw.name,
            category: raw.category,
            density: raw.density,
            viscosity: raw.viscosity,
            specific_heat: raw.specific_heat,
            thermal_conductivity: raw.thermal_conductivity,
            molecular_weight: raw.molecular_weight,
            prandtl_number: raw.prandtl_number,
            has_nasa_poly: raw.nasa_polynomials.is_some(),
        }
    }
}

impl MaterialEntry {
    pub fn is_fluid(&self) -> bool {
        matches!(self.category.to_ascii_lowercase().as_str(), "gas" | "liquid")
    }

    pub fn is_solid(&self) -> bool {
        self.category.eq_ignore_ascii_case("solid")
    }

    pub fn summary_line(&self) -> String {
        let mut s = format!(
            "ρ={:.1} kg/m³ · cp={:.0} J/kgK · k={:.3} W/mK",
            self.density, self.specific_heat, self.thermal_conductivity
        );
        if let Some(mu) = self.viscosity {
            s.push_str(&format!(" · μ={mu:.2e}"));
        }
        if self.has_nasa_poly {
            s.push_str(" · NASA-7");
        }
        s
    }
}

fn builtin_fallback_materials() -> Vec<MaterialEntry> {
    vec![
        MaterialEntry {
            name: "Air".into(),
            category: "gas".into(),
            density: 1.204,
            viscosity: Some(1.825e-5),
            specific_heat: 1005.0,
            thermal_conductivity: 0.0257,
            molecular_weight: 28.966,
            prandtl_number: Some(0.71),
            has_nasa_poly: true,
        },
        MaterialEntry {
            name: "Steel_1.4301".into(),
            category: "solid".into(),
            density: 8000.0,
            viscosity: None,
            specific_heat: 500.0,
            thermal_conductivity: 16.2,
            molecular_weight: 55.845,
            prandtl_number: None,
            has_nasa_poly: false,
        },
        MaterialEntry {
            name: "Water".into(),
            category: "liquid".into(),
            density: 998.2,
            viscosity: Some(1.002e-3),
            specific_heat: 4182.0,
            thermal_conductivity: 0.600,
            molecular_weight: 18.015,
            prandtl_number: Some(6.99),
            has_nasa_poly: false,
        },
    ]
}

/// Scans `resources/materials_db` relative to CWD or `frontend/cockpit_rs`.
pub fn load_materials_db() -> Vec<MaterialEntry> {
    let candidates = [
        Path::new("resources/materials_db"),
        Path::new("../../resources/materials_db"),
        Path::new("../resources/materials_db"),
    ];
    let mut loaded = Vec::new();
    for dir in candidates {
        if !dir.is_dir() {
            continue;
        }
        if let Ok(entries) = std::fs::read_dir(dir) {
            for entry in entries.flatten() {
                let path = entry.path();
                if path.extension().and_then(|e| e.to_str()) != Some("json") {
                    continue;
                }
                if let Ok(text) = std::fs::read_to_string(&path) {
                    if let Ok(raw) = serde_json::from_str::<RawMaterialJson>(&text) {
                        loaded.push(MaterialEntry::from(raw));
                    }
                }
            }
        }
        if !loaded.is_empty() {
            loaded.sort_by(|a, b| a.name.cmp(&b.name));
            return loaded;
        }
    }
    builtin_fallback_materials()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn loads_workspace_materials_db_entries() {
        let mats = load_materials_db();
        assert!(mats.len() >= 3, "expected at least 3 materials, got {}", mats.len());
        let air = mats.iter().find(|m| m.name == "Air").expect("Air material missing");
        assert!((air.density - 1.204).abs() < 1e-3);
        assert!(air.has_nasa_poly);
        let water = mats.iter().find(|m| m.name == "Water").expect("Water material missing");
        assert!(water.is_fluid());
        let steel = mats
            .iter()
            .find(|m| m.name == "Steel_1.4301")
            .expect("Steel_1.4301 material missing");
        assert!(steel.is_solid());
        assert!((steel.thermal_conductivity - 16.2).abs() < 1e-3);
    }
}
