//! Per-field representation presets and coordinated presentation look presets.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use crate::render::colormaps::ColormapId;
use crate::state::post_state::ScalarFieldId;

/// Saved or factory visual representation settings for a single scalar field.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct FieldRepresentationPreset {
    pub colormap: ColormapId,
    pub discrete_bands: u32,
    pub show_iso_lines: bool,
    pub zero_lock: bool,
    pub reverse_lut: bool,
    pub log_scale: bool,
    pub auto_range: bool,
    pub custom_min: Option<f32>,
    pub custom_max: Option<f32>,
}

/// High-level coordinated presentation look presets for the post-processing viewport.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum PresentationLookPreset {
    EngineeringUnlit,
    ThermalPlumeStudio,
    AeroFlowStudio,
    MeshWallQa,
}

impl PresentationLookPreset {
    pub const ALL: [Self; 4] = [
        Self::EngineeringUnlit,
        Self::ThermalPlumeStudio,
        Self::AeroFlowStudio,
        Self::MeshWallQa,
    ];

    pub fn label(self) -> &'static str {
        match self {
            Self::EngineeringUnlit => "Eng. Unlit",
            Self::ThermalPlumeStudio => "Thermal Plume",
            Self::AeroFlowStudio => "Aero Flow",
            Self::MeshWallQa => "Mesh QA",
        }
    }
}

/// Returns the canonical serialization key for `field`.
pub fn field_key(field: ScalarFieldId) -> &'static str {
    match field {
        ScalarFieldId::Temperature => "Temperature",
        ScalarFieldId::Pressure => "Pressure",
        ScalarFieldId::VelocityMag => "VelocityMag",
        ScalarFieldId::Cp => "Cp",
        ScalarFieldId::YPlus => "YPlus",
        ScalarFieldId::QCriterion => "QCriterion",
        ScalarFieldId::Skewness => "Skewness",
        ScalarFieldId::NonOrthogonality => "NonOrthogonality",
    }
}

/// Resolves a canonical field key back to a `ScalarFieldId`.
pub fn field_from_key(k: &str) -> Option<ScalarFieldId> {
    match k {
        "Temperature" => Some(ScalarFieldId::Temperature),
        "Pressure" => Some(ScalarFieldId::Pressure),
        "VelocityMag" => Some(ScalarFieldId::VelocityMag),
        "Cp" => Some(ScalarFieldId::Cp),
        "YPlus" => Some(ScalarFieldId::YPlus),
        "QCriterion" => Some(ScalarFieldId::QCriterion),
        "Skewness" => Some(ScalarFieldId::Skewness),
        "NonOrthogonality" => Some(ScalarFieldId::NonOrthogonality),
        _ => None,
    }
}

/// User-overridable store of per-field representation presets keyed by canonical field name.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct RepresentationPresetStore {
    pub overrides: BTreeMap<String, FieldRepresentationPreset>,
}

impl RepresentationPresetStore {
    /// Returns the built-in factory default representation preset for `field`.
    pub fn default_preset_for(field: ScalarFieldId) -> FieldRepresentationPreset {
        let (colormap, discrete_bands, show_iso_lines, zero_lock) = match field {
            ScalarFieldId::Temperature => (ColormapId::Inferno, 16, true, false),
            ScalarFieldId::Pressure | ScalarFieldId::Cp => {
                (ColormapId::MorelandCoolWarm, 16, true, true)
            }
            ScalarFieldId::VelocityMag => (ColormapId::Aero, 16, true, false),
            ScalarFieldId::QCriterion => (ColormapId::Viridis, 12, false, false),
            ScalarFieldId::YPlus | ScalarFieldId::Skewness | ScalarFieldId::NonOrthogonality => {
                (ColormapId::Ampel, 10, false, false)
            }
        };
        FieldRepresentationPreset {
            colormap,
            discrete_bands,
            show_iso_lines,
            zero_lock,
            reverse_lut: false,
            log_scale: false,
            auto_range: true,
            custom_min: None,
            custom_max: None,
        }
    }

    /// Returns the user override for `field` if saved, otherwise its factory default.
    pub fn preset_for(&self, field: ScalarFieldId) -> FieldRepresentationPreset {
        self.overrides
            .get(field_key(field))
            .copied()
            .unwrap_or_else(|| Self::default_preset_for(field))
    }

    /// Saves a custom representation override for `field`.
    pub fn save_override(&mut self, field: ScalarFieldId, preset: FieldRepresentationPreset) {
        self.overrides.insert(field_key(field).to_string(), preset);
    }

    /// Returns `true` when `field` has a saved override differing from factory fallback lookup.
    pub fn has_override(&self, field: ScalarFieldId) -> bool {
        self.overrides.contains_key(field_key(field))
    }

    /// Removes any saved override for `field`, reverting it to the factory default.
    pub fn reset_field(&mut self, field: ScalarFieldId) {
        self.overrides.remove(field_key(field));
    }

    /// Clears all saved overrides across every scalar field.
    pub fn reset_all(&mut self) {
        self.overrides.clear();
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn field_key_roundtrip_and_factory_defaults() {
        for field in ScalarFieldId::ALL {
            let key = field_key(field);
            assert_eq!(field_from_key(key), Some(field));
        }
        assert_eq!(field_from_key("UnknownField"), None);

        let t = RepresentationPresetStore::default_preset_for(ScalarFieldId::Temperature);
        assert_eq!(t.colormap, ColormapId::Inferno);
        assert_eq!(t.discrete_bands, 16);
        assert!(t.show_iso_lines);
        assert!(!t.zero_lock);

        let p = RepresentationPresetStore::default_preset_for(ScalarFieldId::Pressure);
        assert_eq!(p.colormap, ColormapId::MorelandCoolWarm);
        assert!(p.zero_lock);

        let q = RepresentationPresetStore::default_preset_for(ScalarFieldId::QCriterion);
        assert_eq!(q.colormap, ColormapId::Viridis);
        assert_eq!(q.discrete_bands, 12);
        assert!(!q.show_iso_lines);

        let sk = RepresentationPresetStore::default_preset_for(ScalarFieldId::Skewness);
        assert_eq!(sk.colormap, ColormapId::Ampel);
        assert_eq!(sk.discrete_bands, 10);
    }

    #[test]
    fn store_save_override_reset_and_serde_roundtrip() {
        let mut store = RepresentationPresetStore::default();
        assert!(!store.has_override(ScalarFieldId::Temperature));

        let custom_t = FieldRepresentationPreset {
            colormap: ColormapId::Cividis,
            discrete_bands: 24,
            show_iso_lines: false,
            zero_lock: false,
            reverse_lut: true,
            log_scale: true,
            auto_range: false,
            custom_min: Some(1080.0_f32),
            custom_max: Some(1400.0_f32),
        };
        let custom_u = FieldRepresentationPreset {
            colormap: ColormapId::Schlieren,
            discrete_bands: 8,
            show_iso_lines: true,
            zero_lock: false,
            reverse_lut: false,
            log_scale: false,
            auto_range: true,
            custom_min: None,
            custom_max: None,
        };

        store.save_override(ScalarFieldId::Temperature, custom_t);
        store.save_override(ScalarFieldId::VelocityMag, custom_u);
        assert!(store.has_override(ScalarFieldId::Temperature));
        assert!(store.has_override(ScalarFieldId::VelocityMag));
        assert_eq!(store.preset_for(ScalarFieldId::Temperature), custom_t);
        assert_eq!(store.preset_for(ScalarFieldId::VelocityMag), custom_u);

        let json = serde_json::to_string(&store).expect("serialize store");
        let restored: RepresentationPresetStore =
            serde_json::from_str(&json).expect("deserialize store");
        assert_eq!(restored, store);

        store.reset_field(ScalarFieldId::Temperature);
        assert!(!store.has_override(ScalarFieldId::Temperature));
        assert_eq!(
            store.preset_for(ScalarFieldId::Temperature),
            RepresentationPresetStore::default_preset_for(ScalarFieldId::Temperature)
        );
        assert!(store.has_override(ScalarFieldId::VelocityMag));

        store.reset_all();
        assert!(store.overrides.is_empty());
        assert!(!store.has_override(ScalarFieldId::VelocityMag));
    }

    #[test]
    fn presentation_look_labels_are_pure_ascii() {
        for look in PresentationLookPreset::ALL {
            assert!(look.label().is_ascii(), "non-ASCII label: {:?}", look.label());
        }
    }
}
