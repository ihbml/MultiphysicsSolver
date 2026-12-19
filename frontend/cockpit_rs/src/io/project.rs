//! Declarative, Git-friendly `project.toml` serializer and parser (pure Rust, zero extra crates).

use std::fs;
use std::path::Path;

#[derive(Clone, Debug, PartialEq)]
pub struct ProjectIntent {
    pub schema_version: u32,
    pub geometry_name: String,
    pub import_unit: String,
    pub fluid_material: String,
    pub solid_material: String,
    pub active_modules: Vec<(String, String)>,
    pub cht_scheme: String,
    pub cht_r_contact: f64,
    pub spatial_rules_count: usize,
    pub farfield_multipliers: [f32; 3],
    pub mrf_rpm: f64,
}

impl ProjectIntent {
    /// Serializes to canonical TOML with deterministic sections and alphabetically sorted keys.
    pub fn to_toml_string(&self) -> String {
        let mut out = String::with_capacity(512);
        out.push_str("[project]\n");
        out.push_str(&format!("geometry_name = \"{}\"\n", escape_toml_str(&self.geometry_name)));
        out.push_str(&format!("import_unit = \"{}\"\n", escape_toml_str(&self.import_unit)));
        out.push_str(&format!("schema_version = {}\n", self.schema_version));

        out.push_str("\n[materials]\n");
        out.push_str(&format!("fluid_material = \"{}\"\n", escape_toml_str(&self.fluid_material)));
        out.push_str(&format!("solid_material = \"{}\"\n", escape_toml_str(&self.solid_material)));

        out.push_str("\n[coupling]\n");
        out.push_str(&format!("cht_r_contact = {}\n", fmt_f64(self.cht_r_contact)));
        out.push_str(&format!("cht_scheme = \"{}\"\n", escape_toml_str(&self.cht_scheme)));

        out.push_str("\n[domain]\n");
        out.push_str(&format!(
            "farfield_multipliers = [{}, {}, {}]\n",
            fmt_f32(self.farfield_multipliers[0]),
            fmt_f32(self.farfield_multipliers[1]),
            fmt_f32(self.farfield_multipliers[2]),
        ));
        out.push_str(&format!("mrf_rpm = {}\n", fmt_f64(self.mrf_rpm)));
        out.push_str(&format!("spatial_rules_count = {}\n", self.spatial_rules_count));

        for (id, variant) in &self.active_modules {
            out.push_str("\n[[modules]]\n");
            out.push_str(&format!("id = \"{}\"\n", escape_toml_str(id)));
            out.push_str(&format!("variant = \"{}\"\n", escape_toml_str(variant)));
        }
        out
    }

    /// Parses a canonical `project.toml` string produced by [`Self::to_toml_string`].
    pub fn from_toml_string(s: &str) -> Result<Self, String> {
        let mut p = PendingProject::default();
        let mut section = Section::None;
        let mut cur_mod: Option<(Option<String>, Option<String>)> = None;

        for (idx, raw_line) in s.strip_prefix('\u{feff}').unwrap_or(s).lines().enumerate() {
            let line_no = idx + 1;
            let line = strip_inline_comment(raw_line).trim();
            if line.is_empty() {
                continue;
            }
            if line.starts_with('[') {
                if section == Section::Modules {
                    flush_module(&mut cur_mod, &mut p.active_modules, line_no)?;
                }
                section = parse_section_header(line, &mut p, line_no)?;
                if section == Section::Modules {
                    cur_mod = Some((None, None));
                }
                continue;
            }
            let (key, val) = split_key_value(line, line_no)?;
            match section {
                Section::None => return Err(format!("line {line_no}: key '{key}' before any section header")),
                Section::Project => match key {
                    "geometry_name" => set_once(&mut p.geometry_name, parse_toml_str(val, line_no)?, section, key, line_no)?,
                    "import_unit" => set_once(&mut p.import_unit, parse_toml_str(val, line_no)?, section, key, line_no)?,
                    "schema_version" => set_once(&mut p.schema_version, parse_u32(val, line_no)?, section, key, line_no)?,
                    _ => return Err(format!("line {line_no}: unknown key '{key}' in [project]")),
                },
                Section::Materials => match key {
                    "fluid_material" => set_once(&mut p.fluid_material, parse_toml_str(val, line_no)?, section, key, line_no)?,
                    "solid_material" => set_once(&mut p.solid_material, parse_toml_str(val, line_no)?, section, key, line_no)?,
                    _ => return Err(format!("line {line_no}: unknown key '{key}' in [materials]")),
                },
                Section::Coupling => match key {
                    "cht_r_contact" => set_once(&mut p.cht_r_contact, parse_f64(val, line_no)?, section, key, line_no)?,
                    "cht_scheme" => set_once(&mut p.cht_scheme, parse_toml_str(val, line_no)?, section, key, line_no)?,
                    _ => return Err(format!("line {line_no}: unknown key '{key}' in [coupling]")),
                },
                Section::Domain => match key {
                    "farfield_multipliers" => set_once(&mut p.farfield_multipliers, parse_f32_triple(val, line_no)?, section, key, line_no)?,
                    "mrf_rpm" => set_once(&mut p.mrf_rpm, parse_f64(val, line_no)?, section, key, line_no)?,
                    "spatial_rules_count" => set_once(&mut p.spatial_rules_count, parse_usize(val, line_no)?, section, key, line_no)?,
                    _ => return Err(format!("line {line_no}: unknown key '{key}' in [domain]")),
                },
                Section::Modules => {
                    let Some((id_slot, var_slot)) = cur_mod.as_mut() else {
                        return Err(format!("line {line_no}: internal module parser state error"));
                    };
                    match key {
                        "id" => set_once(id_slot, parse_toml_str(val, line_no)?, section, key, line_no)?,
                        "variant" => set_once(var_slot, parse_toml_str(val, line_no)?, section, key, line_no)?,
                        _ => return Err(format!("line {line_no}: unknown key '{key}' in [[modules]]")),
                    }
                }
            }
        }
        if section == Section::Modules {
            flush_module(&mut cur_mod, &mut p.active_modules, s.lines().count().max(1))?;
        }
        p.finish()
    }

    pub fn save_to_path(&self, path: &Path) -> Result<(), String> {
        if let Some(parent) = path.parent() {
            if !parent.as_os_str().is_empty() {
                fs::create_dir_all(parent).map_err(|e| format!("failed to create '{}': {e}", parent.display()))?;
            }
        }
        fs::write(path, self.to_toml_string()).map_err(|e| format!("failed to write '{}': {e}", path.display()))
    }

    pub fn load_from_path(path: &Path) -> Result<Self, String> {
        let text = fs::read_to_string(path).map_err(|e| format!("failed to read '{}': {e}", path.display()))?;
        Self::from_toml_string(&text)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Section {
    None,
    Project,
    Materials,
    Coupling,
    Domain,
    Modules,
}

impl Section {
    fn name(self) -> &'static str {
        match self {
            Self::None => "<root>",
            Self::Project => "[project]",
            Self::Materials => "[materials]",
            Self::Coupling => "[coupling]",
            Self::Domain => "[domain]",
            Self::Modules => "[[modules]]",
        }
    }
}

#[derive(Default)]
struct PendingProject {
    seen_project: bool,
    seen_materials: bool,
    seen_coupling: bool,
    seen_domain: bool,
    schema_version: Option<u32>,
    geometry_name: Option<String>,
    import_unit: Option<String>,
    fluid_material: Option<String>,
    solid_material: Option<String>,
    active_modules: Vec<(String, String)>,
    cht_scheme: Option<String>,
    cht_r_contact: Option<f64>,
    spatial_rules_count: Option<usize>,
    farfield_multipliers: Option<[f32; 3]>,
    mrf_rpm: Option<f64>,
}

impl PendingProject {
    fn finish(self) -> Result<ProjectIntent, String> {
        Ok(ProjectIntent {
            schema_version: self.schema_version.ok_or("missing required key [project].schema_version")?,
            geometry_name: self.geometry_name.ok_or("missing required key [project].geometry_name")?,
            import_unit: self.import_unit.ok_or("missing required key [project].import_unit")?,
            fluid_material: self.fluid_material.ok_or("missing required key [materials].fluid_material")?,
            solid_material: self.solid_material.ok_or("missing required key [materials].solid_material")?,
            active_modules: self.active_modules,
            cht_scheme: self.cht_scheme.ok_or("missing required key [coupling].cht_scheme")?,
            cht_r_contact: self.cht_r_contact.ok_or("missing required key [coupling].cht_r_contact")?,
            spatial_rules_count: self.spatial_rules_count.ok_or("missing required key [domain].spatial_rules_count")?,
            farfield_multipliers: self.farfield_multipliers.ok_or("missing required key [domain].farfield_multipliers")?,
            mrf_rpm: self.mrf_rpm.ok_or("missing required key [domain].mrf_rpm")?,
        })
    }
}

fn parse_section_header(line: &str, p: &mut PendingProject, line_no: usize) -> Result<Section, String> {
    let sec = match line {
        "[project]" => { mark_unique(&mut p.seen_project, line, line_no)?; Section::Project }
        "[materials]" => { mark_unique(&mut p.seen_materials, line, line_no)?; Section::Materials }
        "[coupling]" => { mark_unique(&mut p.seen_coupling, line, line_no)?; Section::Coupling }
        "[domain]" => { mark_unique(&mut p.seen_domain, line, line_no)?; Section::Domain }
        "[[modules]]" => Section::Modules,
        _ => return Err(format!("line {line_no}: unknown or malformed section '{line}'")),
    };
    Ok(sec)
}

fn mark_unique(flag: &mut bool, header: &str, line_no: usize) -> Result<(), String> {
    if *flag { return Err(format!("line {line_no}: duplicate section '{header}'")); }
    *flag = true;
    Ok(())
}

fn set_once<T>(slot: &mut Option<T>, val: T, sec: Section, key: &str, line_no: usize) -> Result<(), String> {
    if slot.is_some() { return Err(format!("line {line_no}: duplicate key '{key}' in {}", sec.name())); }
    *slot = Some(val);
    Ok(())
}

fn flush_module(cur: &mut Option<(Option<String>, Option<String>)>, out: &mut Vec<(String, String)>, line_no: usize) -> Result<(), String> {
    if let Some((id, var)) = cur.take() {
        let id = id.ok_or_else(|| format!("line {line_no}: [[modules]] entry missing 'id'"))?;
        let var = var.ok_or_else(|| format!("line {line_no}: [[modules]] entry missing 'variant'"))?;
        out.push((id, var));
    }
    Ok(())
}

fn split_key_value(line: &str, line_no: usize) -> Result<(&str, &str), String> {
    let (k, v) = line.split_once('=').ok_or_else(|| format!("line {line_no}: expected 'key = value'"))?;
    let (key, val) = (k.trim(), v.trim());
    if key.is_empty() || !key.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'_' || b == b'-') {
        return Err(format!("line {line_no}: invalid key '{key}'"));
    }
    if val.is_empty() { return Err(format!("line {line_no}: empty value for key '{key}'")); }
    Ok((key, val))
}

fn strip_inline_comment(raw: &str) -> &str {
    let (mut in_basic, mut in_lit, mut escaped) = (false, false, false);
    for (idx, ch) in raw.char_indices() {
        if in_basic {
            if escaped { escaped = false; } else if ch == '\\' { escaped = true; } else if ch == '"' { in_basic = false; }
        } else if in_lit {
            if ch == '\'' { in_lit = false; }
        } else if ch == '"' { in_basic = true; } else if ch == '\'' { in_lit = true; } else if ch == '#' { return &raw[..idx]; }
    }
    raw
}

fn escape_toml_str(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for ch in s.chars() {
        match ch {
            '\\' => out.push_str("\\\\"), '"' => out.push_str("\\\""), '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"), '\t' => out.push_str("\\t"), '\u{0008}' => out.push_str("\\b"),
            '\u{000C}' => out.push_str("\\f"),
            c if (c as u32) < 0x20 || c == '\u{007F}' => out.push_str(&format!("\\u{:04x}", c as u32)),
            c => out.push(c),
        }
    }
    out
}

fn parse_toml_str(raw: &str, line_no: usize) -> Result<String, String> {
    if let Some(inner) = raw.strip_prefix('\'').and_then(|r| r.strip_suffix('\'')) {
        if inner.contains('\'') { return Err(format!("line {line_no}: unexpected quote in literal string")); }
        return Ok(inner.to_string());
    }
    let Some(inner) = raw.strip_prefix('"').and_then(|r| r.strip_suffix('"')) else {
        return Err(format!("line {line_no}: expected quoted string, got '{raw}'"));
    };
    let (mut out, mut chars) = (String::with_capacity(inner.len()), inner.chars());
    while let Some(ch) = chars.next() {
        if ch != '\\' { out.push(ch); continue; }
        match chars.next() {
            Some('\\') => out.push('\\'), Some('"') => out.push('"'), Some('n') => out.push('\n'),
            Some('r') => out.push('\r'), Some('t') => out.push('\t'), Some('b') => out.push('\u{0008}'),
            Some('f') => out.push('\u{000C}'),
            Some('u') => out.push(parse_unicode_escape(&mut chars, 4, line_no)?),
            Some('U') => out.push(parse_unicode_escape(&mut chars, 8, line_no)?),
            Some(other) => return Err(format!("line {line_no}: invalid escape '\\{other}'")),
            None => return Err(format!("line {line_no}: trailing backslash in string")),
        }
    }
    Ok(out)
}

fn parse_unicode_escape(chars: &mut std::str::Chars<'_>, digits: usize, line_no: usize) -> Result<char, String> {
    let mut hex = String::with_capacity(digits);
    for _ in 0..digits {
        hex.push(chars.next().ok_or_else(|| format!("line {line_no}: truncated unicode escape"))?);
    }
    let code = u32::from_str_radix(&hex, 16).map_err(|_| format!("line {line_no}: invalid unicode escape '\\u{hex}'"))?;
    char::from_u32(code).ok_or_else(|| format!("line {line_no}: invalid unicode scalar 0x{hex}"))
}

fn parse_u32(raw: &str, line_no: usize) -> Result<u32, String> {
    raw.parse::<u32>().map_err(|_| format!("line {line_no}: invalid u32 '{raw}'"))
}

fn parse_usize(raw: &str, line_no: usize) -> Result<usize, String> {
    raw.parse::<usize>().map_err(|_| format!("line {line_no}: invalid usize '{raw}'"))
}

fn parse_f64(raw: &str, line_no: usize) -> Result<f64, String> {
    match raw {
        "nan" | "+nan" | "-nan" => Ok(f64::NAN),
        "inf" | "+inf" => Ok(f64::INFINITY),
        "-inf" => Ok(f64::NEG_INFINITY),
        _ => raw.parse::<f64>().map_err(|_| format!("line {line_no}: invalid f64 '{raw}'")),
    }
}

fn parse_f32(raw: &str, line_no: usize) -> Result<f32, String> {
    match raw {
        "nan" | "+nan" | "-nan" => Ok(f32::NAN),
        "inf" | "+inf" => Ok(f32::INFINITY),
        "-inf" => Ok(f32::NEG_INFINITY),
        _ => raw.parse::<f32>().map_err(|_| format!("line {line_no}: invalid f32 '{raw}'")),
    }
}

fn parse_f32_triple(raw: &str, line_no: usize) -> Result<[f32; 3], String> {
    let inner = raw.strip_prefix('[').and_then(|r| r.strip_suffix(']'))
        .ok_or_else(|| format!("line {line_no}: expected '[f32, f32, f32]' array, got '{raw}'"))?;
    let parts: Vec<&str> = inner.split(',').map(str::trim).collect();
    if parts.len() != 3 || parts.iter().any(|p| p.is_empty()) {
        return Err(format!("line {line_no}: farfield_multipliers must have exactly 3 entries"));
    }
    Ok([parse_f32(parts[0], line_no)?, parse_f32(parts[1], line_no)?, parse_f32(parts[2], line_no)?])
}

fn fmt_f64(v: f64) -> String {
    if v.is_nan() { return "nan".to_string(); }
    if v.is_infinite() { return if v.is_sign_negative() { "-inf" } else { "inf" }.to_string(); }
    let s = format!("{v}");
    if s.contains('.') || s.contains('e') || s.contains('E') { s } else { format!("{s}.0") }
}

fn fmt_f32(v: f32) -> String {
    if v.is_nan() { return "nan".to_string(); }
    if v.is_infinite() { return if v.is_sign_negative() { "-inf" } else { "inf" }.to_string(); }
    let s = format!("{v}");
    if s.contains('.') || s.contains('e') || s.contains('E') { s } else { format!("{s}.0") }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn project_toml_roundtrip_is_deterministic() {
        let intent = ProjectIntent {
            schema_version: 1,
            geometry_name: "turbine_blade \"revA\" \\ stage1.stp".to_string(),
            import_unit: "mm".to_string(),
            fluid_material: "Air".to_string(),
            solid_material: "Steel_1.4301".to_string(),
            active_modules: vec![
                ("Viscous".to_string(), "SST k-omega".to_string()),
                ("Energy".to_string(), "Coupled CHT".to_string()),
            ],
            cht_scheme: "Coupled CHT".to_string(),
            cht_r_contact: 1.2e-4_f64,
            spatial_rules_count: 3,
            farfield_multipliers: [5.0_f32, 6.5_f32, 10.0_f32],
            mrf_rpm: 12000.0_f64,
        };
        let t1 = intent.to_toml_string();
        let parsed = ProjectIntent::from_toml_string(&t1).expect("valid TOML");
        assert_eq!(parsed, intent);
        assert_eq!(parsed.to_toml_string(), t1);
        assert!(t1.find("[project]").unwrap() < t1.find("[materials]").unwrap());
        assert!(t1.find("[materials]").unwrap() < t1.find("[coupling]").unwrap());
        assert!(t1.find("[coupling]").unwrap() < t1.find("[domain]").unwrap());
        assert!(t1.find("[domain]").unwrap() < t1.find("[[modules]]").unwrap());
        assert!(t1.contains("mrf_rpm = 12000.0"));
        assert!(t1.contains("farfield_multipliers = [5.0, 6.5, 10.0]"));
        let err = ProjectIntent::from_toml_string("[project]\nimport_unit = \"mm\"\n");
        assert!(err.is_err());
    }
}
