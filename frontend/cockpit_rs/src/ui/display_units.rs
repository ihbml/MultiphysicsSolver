//! Display unit preferences and zero-allocation SI <-> display conversions.
//!
//! All internal solver, geometry, and IPC values remain strictly SI (`K`, `Pa`, `m`).
//! Labels use pure ASCII (`degC`, `um`) to avoid missing-glyph tofu in bitmap fonts.

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TempUnit {
    Kelvin,
    Celsius,
}

impl TempUnit {
    pub const ALL: [Self; 2] = [Self::Kelvin, Self::Celsius];

    pub fn label(self) -> &'static str {
        match self {
            Self::Kelvin => "K",
            Self::Celsius => "degC",
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PressureUnit {
    Pascal,
    Kilopascal,
    Bar,
}

impl PressureUnit {
    pub const ALL: [Self; 3] = [Self::Pascal, Self::Kilopascal, Self::Bar];

    pub fn label(self) -> &'static str {
        match self {
            Self::Pascal => "Pa",
            Self::Kilopascal => "kPa",
            Self::Bar => "bar",
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LengthUnit {
    Meter,
    Millimeter,
    Micrometer,
}

impl LengthUnit {
    pub const ALL: [Self; 3] = [Self::Meter, Self::Millimeter, Self::Micrometer];

    pub fn label(self) -> &'static str {
        match self {
            Self::Meter => "m",
            Self::Millimeter => "mm",
            Self::Micrometer => "um",
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct DisplayUnitPrefs {
    pub temp: TempUnit,
    pub pressure: PressureUnit,
    pub length: LengthUnit,
}

impl Default for DisplayUnitPrefs {
    fn default() -> Self {
        Self {
            temp: TempUnit::Kelvin,
            pressure: PressureUnit::Pascal,
            length: LengthUnit::Meter,
        }
    }
}

impl DisplayUnitPrefs {
    /// Converts a value in SI units (`"K"`, `"Pa"`, `"m"`) to the configured display unit.
    /// Unknown SI unit tags pass through unchanged with zero allocations.
    pub fn si_to_display<'a>(self, unit_si: &'a str, v: f64) -> (f64, &'a str) {
        match unit_si {
            "K" => match self.temp {
                TempUnit::Kelvin => (v, self.temp.label()),
                TempUnit::Celsius => (v - 273.15_f64, self.temp.label()),
            },
            "Pa" => match self.pressure {
                PressureUnit::Pascal => (v, self.pressure.label()),
                PressureUnit::Kilopascal => (v / 1000.0_f64, self.pressure.label()),
                PressureUnit::Bar => (v / 100_000.0_f64, self.pressure.label()),
            },
            "m" => match self.length {
                LengthUnit::Meter => (v, self.length.label()),
                LengthUnit::Millimeter => (v * 1000.0_f64, self.length.label()),
                LengthUnit::Micrometer => (v * 1_000_000.0_f64, self.length.label()),
            },
            other => (v, other),
        }
    }

    /// Converts a value entered in the configured display unit back to SI (`"K"`, `"Pa"`, `"m"`).
    /// Unknown SI unit tags pass through unchanged.
    pub fn display_to_si(self, unit_si: &str, v: f64) -> f64 {
        match unit_si {
            "K" => match self.temp {
                TempUnit::Kelvin => v,
                TempUnit::Celsius => v + 273.15_f64,
            },
            "Pa" => match self.pressure {
                PressureUnit::Pascal => v,
                PressureUnit::Kilopascal => v * 1000.0_f64,
                PressureUnit::Bar => v * 100_000.0_f64,
            },
            "m" => match self.length {
                LengthUnit::Meter => v,
                LengthUnit::Millimeter => v / 1000.0_f64,
                LengthUnit::Micrometer => v / 1_000_000.0_f64,
            },
            _ => v,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn display_units_si_roundtrip_exact() {
        let def = DisplayUnitPrefs::default();
        assert_eq!(def.si_to_display("K", 300.0), (300.0, "K"));
        assert_eq!(def.si_to_display("Pa", 101_325.0), (101_325.0, "Pa"));
        assert_eq!(def.si_to_display("m", 0.025), (0.025, "m"));

        for &temp in &TempUnit::ALL {
            for &pressure in &PressureUnit::ALL {
                for &length in &LengthUnit::ALL {
                    let prefs = DisplayUnitPrefs { temp, pressure, length };
                    for &(unit, val) in &[("K", 1413.15_f64), ("Pa", 101_325.0_f64), ("m", 0.0125_f64), ("m/s", 42.5_f64)] {
                        let (disp, lbl) = prefs.si_to_display(unit, val);
                        let back = prefs.display_to_si(unit, disp);
                        assert!((back - val).abs() < 1.0e-9_f64, "roundtrip {unit} ({lbl}): {val} -> {disp} -> {back}");
                    }
                }
            }
        }

        let alt = DisplayUnitPrefs { temp: TempUnit::Celsius, pressure: PressureUnit::Bar, length: LengthUnit::Micrometer };
        assert_eq!(alt.si_to_display("K", 273.15), (0.0, "degC"));
        assert_eq!(alt.si_to_display("Pa", 250_000.0), (2.5, "bar"));
        assert_eq!(alt.si_to_display("m", 0.002), (2000.0, "um"));
        assert_eq!(alt.si_to_display("kg/s", 1.2), (1.2, "kg/s"));
    }
}
