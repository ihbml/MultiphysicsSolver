# Frontend-Anforderungen an das Backend (v0.2.0 — Option C: Rust + `wgpu` + `egui`)

> **Zweck dieser Datei:**  
> In dieser Spezifikation definiert die **Frontend-Instanz**, welche Schnittstellen, Datenstrukturen, Schemata und Rückmeldungen sie vom **Backend** benötigt und welche strukturierten **UI/UX-Inputs** das neue native Rust-Cockpit (**Option C: `wgpu` DX12/Vulkan + `egui` im nTop-/Blender-Stil**) an das Backend übergibt.  
> **Visuelle & farbliche Referenz:** Siehe `frontend/design_reference/DESIGN_REFERENCE.md` und `frontend/design_reference/palettes.json`.

---

## 1. Neue Zwei-Kanal-Schnittstellenarchitektur (Rust Cockpit <-> Backend)

Da das Frontend als eigenständige, kompilierte **Rust-Desktop-Applikation** läuft (0 % Idle-GPU, 120+ FPS, kein Browser-/WebSocket-RAM-Limit), kommuniziert es über zwei klar getrennte Kanäle mit dem Backend:

### Kanal A — High-Speed Zero-Copy Datenpfad (Natives Rust / Binärpuffer)
Für große 3D-Geometrien, Volumengitter (`polyMesh`) und Skalar-/Vektorfelder wird **niemals JSON** verwendet:
1. **Direktes Rust-Crate-Linking (`rlib`):**  
   Das Frontend bindet `backend/native_rust/foam_fast_io` direkt als native Cargo-Dependency ein (`FoamMesh`, `FoamBoundaryPatch`, `FoamField`, `FoamFieldData`).
2. **Flache Binärpuffer für CAD-Tessellierung & Mesh-Preview:**  
   Vor dem Schreiben eines vollständigen OpenFOAM-Cases liefert die `CADGeometryEngine` bzw. `MeshEngine` flache Binär-Arrays (oder eine `.bin`/Memory-Map-Datei im Case-Scratch-Ordner) für sofortiges GPU-Uploading.

### Kanal B — Steuerungs-, Schema- & Telemetrie-Kanal (JSON-RPC 2.0 / NDJSON IPC)
Für Konfiguration, CAD-Audit, Vernetzungsstart, Physik-Registry und Solver-Steuerung kommuniziert das Rust-Frontend über einen lokalen IPC-Kanal (**JSON-RPC 2.0, eine Nachricht pro Zeile als NDJSON über `stdin/stdout` oder Named Pipe**, Diagnose-Logs strikt getrennt auf `stderr`) mit dem Python-Orchestrator.
* **Asynchrone Jobs & Abbruch-Sicherheit:** Langläufer (`geometry.import`, `mesh.generate`, `solver.start`) liefern sofort eine `job_id` und senden danach Fortschritts-, Abschluss- oder Fehler-Events. Über `job.cancel` abgebrochene Jobs dürfen **niemals** ein scheinbar gültiges Teil-Ergebnis veröffentlichen.
* **Methoden-Übersicht (vom Backend mit Status *vorhanden / geplant / nicht unterstützt* zu bestätigen):**

| Methode | Wesentliche Inputs | Benötigte Antwort / Events | Backend-Status |
| :--- | :--- | :--- | :--- |
| `system.hello` | `protocol_version` | Backend-Version, Fähigkeiten (`capabilities`), unterstützte Formate | **vorhanden** (M5D / `backend/ipc/`) |
| `schema.get` | Modul- / Solver-Auswahl | Parameter-Definitionen, Typen, Defaults, Grenzen, SI-Dimensionen, `visible_if` | **vorhanden** (M5D / `ModuleRegistry.export_ui_schema()`) |
| `geometry.import` | Pfad, Format, Quell-Einheit, Toleranzen | `job_id` $\rightarrow$ `geometry_id`, `geometry_revision`, Bounds, Patch-Liste, Binär-Deskriptor, Leck-Diagnose | **vorhanden** (M5D / Paket 1 Binary Buffer) |
| `geometry.patches.update` | `geometry_id`, `geometry_revision`, Flächen-IDs, Patchname/-typ | Aktualisierte Patchliste, neue `geometry_revision`, Validierungsfehler | **vorhanden** (M5D / Revisionsinkrementierung) |
| `mesh.generate` | `geometry_id`, Domain, Größenfelder, Verfeinerung, Grenzschicht | `job_id` $\rightarrow$ `mesh_revision`, `polyMesh`-Pfad, Qualitätsfelder (`skewness`, `nonOrtho`, `amips`, `is_folded`) | **vorhanden** (M5D / Paket 2 Binary Buffer) |
| `job.cancel` | `job_id` | Bestätigung des sauberen Abbruchs & Bereinigung unvollständiger Artefakte | **vorhanden** (M5D / `AsyncJobManager.cancel_job()`) |
| `case.validate` / `case.generate` | Aktive Physikmodule, Materialien, BCs, Numerik | Strukturierte Fehler/Warnungen (`parameter_path`, `code`) bzw. Case-Pfad | **vorhanden** (M5D / `CaseGenerator`) |
| `solver.start` / `write_now` / `stop_graceful` / `abort` | `case_id` / `run_id` | Eindeutiger Laufzustand (`started`, `running`, `stopping`, `completed`, `failed`, `aborted`) | **vorhanden** (M5D / `WslSimulationRunner`) |
| `results.list_times` / `list_fields` / `load` | `case_id`, Zeitpunkt, Feldauswahl | Verfügbare Zeitpunkte, Feld-Metadaten (inkl. SI-Dimensionsvektor & Lokalisierung) und Buffer-Deskriptor | **vorhanden** (M5D / `FoamReader` + Owner-Fallback) |

> **Strikte Einheiten- & Dimensionsregeln:**  
> 1. **SI-Normierung vor Übergabe:** Das Frontend parst Eingaben wie `12 mm`, `850 C` oder `3 bar` und übergibt Zahlenwerte im Kontrakt ausschließlich in definierten SI-Basiseinheiten (`m`, `K`, `Pa`, `rad`, `s`). Ausnahmen (z. B. Winkel in Grad für OpenFOAM `nonOrthogonality`) müssen im Schema explizit als `unit_si: "deg"` deklariert sein.  
> 2. **Absolutdruck vs. Relativdruck:** Im Schema und in Feldern muss explizit zwischen Absolutdruck $p$ (`pressure_abs`) und Relativ-/hydrostatischem Druck $p - p_\infty$ bzw. `p_rgh` (`pressure_rel`) unterschieden werden.  
> 3. **Niemals Einheiten aus dem Feldnamen erraten:** In OpenFOAM hat `p` bei inkompressiblen Solvern (`simpleFoam`) die Dimension $[0, 2, -2, 0, 0, 0, 0]$ ($\text{m}^2/\text{s}^2$, kinematischer Druck $p/\rho$), bei kompressiblen Solvern dagegen $[1, -1, -2, 0, 0, 0, 0]$ ($\text{Pa}$). Maßgeblich ist ausschließlich der 7-teilige Dimensionsvektor `[kg, m, s, K, mol, A, cd]`.  
> 4. **Ziel-$y^+$ vs. erste Zellhöhe $\Delta y_1$:** Nicht stillschweigend austauschbar! Das Meshing-Backend erhält immer die geometrische Höhe `first_layer_thickness_m` ($\Delta y_1$ in $\text{m}$). Ein $y^+$-Schätzer im UI dient nur als Vorberechnungshilfe unter expliziter Angabe von $(U_\infty, \rho, \mu, L_{\text{ref}})$.

---

## 1.B Geometrie- und Feld-Buffer-Vertrag (Revisions- & Lokalisierungssicherheit)

Jeder zwischen Backend und Frontend ausgetauschte Geometrie- oder Felddatensatz (egal ob via `foam_fast_io` oder Binärpuffer) benötigt einen eindeutigen Deskriptor:
* **Identität & Revision:** `dataset_id` sowie `geometry_revision` bzw. `mesh_revision`. Patch-IDs (`face_group_id`) sind nur innerhalb derselben Revision stabil; nach einem Remeshing dürfen alte Zuordnungen nicht ungeprüft weiterverwendet werden.
* **Speicherlayout:** Koordinatensystem (rechtshändig, Achsenkonvention, Längeneinheit `m`), Datentyp (`f32` / `f64` / `u32`), Komponentenanzahl ($1$ Skalar, $3$ Vektor, $6$ symm. Tensor, $9$ Tensor), Elementanzahl, Endianness (`little_endian`), Stride sowie klare Ownership-/Lebensdauer-Regeln.
* **Zwingende Feld-Lokalisierung (`location: "cell" | "point" | "face" | "boundary_patch"`):**
  * **Zelldaten (`cell`):** Qualitätsmetriken (`nonOrthogonality`, `skewness`, `amips`) und `NaN`-Markierungen gehören zur Zelle und werden im 3D-Viewport **flach (faceted, ohne Knoten-Interpolation)** gezeichnet, damit einzelne defekte Zellen nicht zwischen intakten Nachbarn weichgezeichnet werden.
  * **Wand-/Randdaten (`boundary_patch`):** Größen wie Wandtemperatur $T_w$, `yPlus` oder Wandschubspannung dürfen **niemals stillschweigend durch interpolierte Zellzentrenwerte ersetzt** werden. Fehlen echte `boundaryField`-Werte oder liegt `zeroGradient` vor, muss die Herkunft im Deskriptor explizit als `source: "boundary_field" | "owner_cell_fallback"` gekennzeichnet sein.

---

## 2. Was das UI/UX an Inputs liefert -> Was das Backend bereitstellen muss

Die Benutzeroberfläche ist nach Blender-Vorbild in **Workspaces** oben und einen **nTop-Block-Stack** links gegliedert. Daraus ergeben sich folgende konkrete Schnittstellenpakete:

### Paket 1: CAD-Import, Audit & Patch-Zuweisung (`backend/geometry/`)

* **Inputs vom Frontend (UI -> Backend):**
  ```json
  {
    "command": "cad.import_and_audit",
    "file_path": "resources/CADTestSamples/ComplexGeometryExample/BladeFullRev1CFD.stp",
    "source_unit": "mm",
    "chordal_tolerance_m": 0.0001,
    "angular_deflection_deg": 10.0,
    "domain_mode": "cht_conjugate"
  }
  ```
  * Sowie Patch-Umbenennung / Gruppierung durch Klick auf Flächen im 3D-Viewport: `cad.assign_patches` (`surface_group_ids` $\rightarrow$ `patch_name`: z. B. `inlet`, `outlet`, `blade_wall`, `cooling_channels`, `patch_type`: `wall` | `patch` | `symmetry` | `empty`).

* **Benötigter Output vom Backend (Backend -> Frontend):**
  1. **Tessellierter Binär-Geometriepuffer** zur Darstellung im MatCap/Cavity-CAD-Shader und für **Raycasting-Selektion einzelner CAD-Flächen (`#004AFD` Electric Blue)**:
     * `vertices`: `[f64; 3 * N_verts]` (für Camera-Relative `f64` $\rightarrow$ `f32` Berechnung)
     * `normals`: `[f32; 3 * N_verts]`
     * `triangles`: `[u32; 3 * N_tris]`
     * `face_group_id`: `[u32; N_tris]` (damit ein Klick auf ein Dreieck das gesamte CAD-Face / den Patch selektiert!)
  2. **Strukturierter Audit-Report (JSON):**
     * `bounding_box`: `{"min": [x, y, z], "max": [x, y, z]}`
     * `is_watertight`: `bool`, `surface_area_m2`: `float`, `volume_m3`: `float`
     * **Defekt-Koordinaten zum direkten 3D-Highlighting:** Liste offener Kanten (`open_edge_segments: [[p1, p2], ...]`) und Non-Manifold-Kanten, damit das Frontend Lecks sofort rot (`#EF233C`) / Acid Lime (`#B9F500`) am Bauteil anleuchten kann!

---

### Paket 2: Vernetzung & Gitterqualitäts-Inspektion (`backend/meshing/`)

* **Inputs vom Frontend (UI -> Backend):**
  ```json
  {
    "command": "mesh.generate",
    "case_dir": "cases/turbine_blade_run01",
    "strategy": "octree_hexcore",
    "domain_mode": "fluid_external",
    "base_cell_size_m": 0.005,
    "refinement_zones": [
      { "target_patch": "blade_wall", "level": 3, "radius_m": 0.01 }
    ],
    "boundary_layers": {
      "enabled": true,
      "patches": ["blade_wall"],
      "n_layers": 15,
      "first_layer_thickness_m": 1.2e-5,
      "expansion_ratio": 1.2
    },
    "cut_cell_settings": {
      "small_cell_ratio": 0.15,
      "wsrd_target_alpha": 0.5
    }
  }
  ```

* **Benötigter Output vom Backend (Backend -> Frontend):**
  1. Exportiertes `constant/polyMesh` im Case-Ordner (wird vom Frontend sofort per Zero-Copy über `foam_fast_io::load_poly_mesh` geladen).
  2. **Zellqualitäts-Felder für die Ampel-Colormap (`traffic_light`):**
     * Entweder direkt als OpenFOAM-Felder in `0/` (`skewness`, `nonOrthogonality`, `aspectRatio`, `cellVolume`, `wsrdWeights`, `amipsEnergy`) oder als binärer Qualitäts-Dump (`[f32; N_cells]` pro Metrik).
     * Liste kritischer / invertierter Flächen (`folded_face_indices` aus `mf.is_folded`), damit der User im *Mesh-Inspection-Workspace* per Slider alle Zellen mit z. B. $\text{Non-Orthogonality} > 65^\circ$ isolieren kann.
  3. **Kompakter Mesh-Summary-Report:** `n_cells`, `n_points`, `n_faces`, Zelltyp-Aufschlüsselung (`hex`, `prism`, `polyhedron`), `max_skewness`, `max_non_ortho`, `min_volume`.

---

### Paket 3: Deklaratives Physik-Schema & Randbedingungen (`ModuleRegistry` & `CaseGenerator`)

Damit das Rust-Frontend den **nTop-Block-Stack** auf der linken Seite dynamisch und typsicher aufbauen kann, benötigt es vom Backend einen Schema-Export (`registry.export_ui_schema()`):

#### A. Format-Vorgabe für das Modul- & Parameter-Schema (Backend -> Frontend)
```json
{
  "module_id": "Viscous",
  "display_name": "Viscous & Turbulence",
  "ui_category": "flow_turbulence",
  "description": "RANS / LES Turbulenzmodellierung und Wandfunktionen",
  "variants": ["Inviscid", "Laminar", "Spalart-Allmaras", "k-epsilon", "k-omega SST", "LES WALE"],
  "default_variant": "k-omega SST",
  "requires_modules": [],
  "parameters": {
    "turbulence_intensity": {
      "type": "float",
      "label": "Turbulenzintensität I",
      "description": "Freistrom-Turbulenzgrad am Einlass",
      "default": 0.05,
      "min": 0.001,
      "max": 0.50,
      "unit_si": "-",
      "display_unit_default": "%",
      "visible_if": { "variant_not_in": ["Inviscid", "Laminar"] }
    },
    "wall_treatment": {
      "type": "select",
      "label": "Wandbehandlung",
      "options": ["lowRe_yPlus1", "nutkWallFunction"],
      "default": "lowRe_yPlus1",
      "visible_if": { "variant_in": ["k-omega SST", "Spalart-Allmaras"] }
    }
  }
}
```

#### B. Fachliche Parameter-Anforderungen je Physik-Modul
1. **Viscous & Turbulence:** `model_variant` (`Inviscid`, `Laminar`, `Spalart-Allmaras`, `k-epsilon` [Standard/RNG/Realizable], `k-omega SST` [Standard/SAS], `LES WALE` / `Smagorinsky`), Turbulenzintensität $I$, turbulentes Längenmaß $L$ bzw. $\mu_t / \mu$, Schalter `Wall Functions` ($y^+ > 30$ vs. $y^+ \approx 1$).
2. **Energy & Heat:** `sensibleEnthalpy` vs. `sensibleInternalEnergy`, Referenztemperatur $T_{\text{ref}}$, CHT-Kopplungsmodus für Festkörperzonen.
3. **Species & Chemistry:** Reaktionsmodell (`Finite-Rate / Eddy-Dissipation`, `Surface Heterogeneous Kinetics / Generic Catalysis`, `Inert Species Transport`), Pfad zur Chemkin-/OpenFOAM-`reactions`-Datei, benutzerdefinierte Speziesliste (`species`), Auswahl der katalytischen `cellZone` / `patch`.
4. **Discrete Phase (DPM):** Injektions-Typ (`Surface`, `Point-Cone`, `Volume`), Startposition & Richtungsvektor (im 3D-Viewport per Gizmo platzierbar!), Durchmesserverteilung (`Monodispers`, `Rosin-Rammler`, `Normal`), Massenstrom $[\text{kg/s}]$, Partikeldichte $\rho_p$, Kopplung (`1-Way` vs. `2-Way`).
5. **Radiation:** Modell (`P1`, `fvDOM`), Winkeldiskretisierung ($n_\phi, n_\theta$), Absorptionskoeffizient $a$ $[1/\text{m}]$, Streukoeffizient $\sigma_s$ $[1/\text{m}]$.
6. **Battery Thermal:** `ECM 2-RC`, Nennkapazität $[\text{Ah}]$, $R_0 [\Omega]$, $R_1, C_1, R_2, C_2$, Entropiekoeffizient $dU/dT [\text{V/K}]$, Arrhenius-Thermal-Runaway-Trigger.
7. **Eulerian Wall Film (EWF):** Filmdichte $\rho_f$, Viskosität $\nu_f$, Verdampfungsmodell (`None`, `StandardEvaporation`), kritische Ablöseschubspannung $\tau_{\text{crit}}$.
8. **Multiphase / Porous / Acoustics / Ablation / MHD:** Analoge Parameterdefinitionen (Oberflächenspannung $\sigma$ für VoF; Darcy-Forchheimer-Tensoren $D, F$ + lokale Koordinatenachsen für Porous; FWH-Mikrofonkoordinaten für Acoustics; Magnetfeldvektor $\mathbf{B}_0$ für MHD).

#### C. Randbedingungs- & Material-Übergabe (UI -> Backend `CaseGenerator`)
Das Frontend sendet pro Patch aus `FoamMesh.boundaries` eine typisierte Zuordnung:
* `patch_name` $\rightarrow$ `bc_preset` (`velocity_inlet`, `mass_flow_inlet`, `total_pressure_inlet`, `pressure_outlet`, `no_slip_wall_adiabatic`, `no_slip_wall_fixed_T`, `no_slip_wall_heat_flux`, `cht_coupled_wall`, `symmetry`, `cyclic_ami`) + zugehörige SI-Werte.
* Material-Auswahl aus `resources/materials_db/` (inkl. Abfrage-Endpunkt `materials.list` für Stoffwerte, NASA-Polynome & Wärmeleitfähigkeit).
* Das Backend liefert vor dem Start über `case.validate_and_preview` eventuelle Inkonsistenzen (`errors`, `warnings`) sowie den automatisch gewählten OpenFOAM-Solvernamen zurück.

---

### Paket 3.B (v0.3.0): Ansys-konforme Modul-Schemata, Turbulenz-Konstanten, Thermische Wand-BCs & Rechtsklick-Payloads

Um die am **2026-12-20** in `frontend/design_reference/assets/AnsysOptions/` hinterlegten Referenzmasken (aktuell 16 Screenshots) sowie die darauf aufbauende native UI-Struktur (tab-basierte Modul-Konfiguration, Rechtsklick-Kontextaktionen auf Patches/Blöcken, kontextbezogene Defaults) deklarativ aus `ModuleRegistry.export_ui_schema()` / `schema.get` zu speisen, wird **Paket 3** rückwärtskompatibel erweitert.

#### A. Schema-Erweiterungen für `schema.get` / `ModuleRegistry.export_ui_schema()` (rückwärtskompatibel)

Alle bestehenden Felder aus Paket 3.A bleiben unverändert gültig. In `ParameterSchema` (pro Eintrag unter `parameters.<key>`) werden folgende **optionale** Felder ergänzt:

| Feld | Typ | Beschreibung |
| :--- | :--- | :--- |
| `tab` | `string` (optional) | Ziel-Tab im Modul-Konfigurationsdialog (z. B. `"Model"`, `"Options"`, `"Constants"`, `"Thermal"`, `"Shell"`, `"Solidification"`). Ohne Angabe fällt das UI auf `"General"` zurück. |
| `group` | `string` (optional) | Visuelle Untergruppe / Sektion innerhalb des Tabs (z. B. `"SST Coefficients"`, `"Curvature & Corner"`, `"Radiation"`, `"Segregation"`). |
| `support_status` | `"supported" \| "planned" \| "unsupported"` (optional) | Kennzeichnet im Frontend, ob der Parameter vom `CaseGenerator` bereits nativ exportiert wird oder nur als Platzhalter/Planung geführt ist. |

Erweiterte **`visible_if`-Prädikate** (alle Bedingungen in einem Objekt werden logisch UND-verknüpft; bestehende Schlüssel bleiben erhalten):

| Prädikat | Werttyp | Bedeutung |
| :--- | :--- | :--- |
| `variant_in` | `string[]` | *(bestehend)* Sichtbar, wenn `model_variant` in der Liste liegt. |
| `variant_not_in` | `string[]` | *(bestehend)* Sichtbar, wenn `model_variant` nicht in der Liste liegt. |
| `param_eq` | `{ "key": string, "value": any }` | *(neu)* Sichtbar, wenn Parameter `key` exakt gleich `value` ist. |
| `param_in` | `{ "key": string, "values": any[] }` | *(neu)* Sichtbar, wenn Parameter `key` in `values` enthalten ist. |
| `param_bool_true` | `string` | *(neu)* Sichtbar, wenn der boolesche Parameter mit Namen `string` auf `true` steht. |

Beispiel-Auszug (rückwärtskompatibel zu Paket 3.A):
```json
{
  "ccurv": {
    "type": "float",
    "label": "Curvature Correction C_curv",
    "tab": "Options",
    "group": "Curvature & Corner",
    "default": 1.0,
    "min": 0.0,
    "max": 5.0,
    "unit_si": "-",
    "visible_if": {
      "variant_in": ["k-omega SST", "k-omega BSL", "k-omega GEKO", "Spalart-Allmaras"],
      "param_bool_true": "curvature_correction"
    }
  },
  "h_conv_w_m2k": {
    "type": "float",
    "label": "Wärmeübergangskoeffizient h",
    "tab": "Thermal",
    "group": "Convection",
    "default": 10.0,
    "min": 0.0,
    "unit_si": "W/(m^2*K)",
    "visible_if": {
      "param_in": { "key": "thermal_bc_mode", "values": ["Convective Heat Transfer", "Mixed"] }
    }
  }
}
```

#### B. Parameter-Tabellen für `Energy` & Thermische Wand-BCs (`module_id: "Energy"`)

Bestehende Modul-Parameter (`t_ref_k`, `cht_coupling_mode`, Varianten `sensibleEnthalpy` / `sensibleInternalEnergy`) bleiben erhalten. Ergänzende Parameter für thermische Wandrandbedingungen, **Shell Conduction** und **Solidification & Melting**:

| Key | Typ | SI-Einheit | Default | Sichtbarkeitsbedingung (`visible_if`) | OpenFOAM-Ziel |
| :--- | :--- | :--- | :--- | :--- | :--- |
| `thermal_bc_mode` | `select` (`Heat Flux`, `Temperature`, `Convective Heat Transfer`, `Radiation`, `Mixed`, `Coupled (CHT)`, `System Coupling`) | `-` | `"Heat Flux"` | immer | `0/T` (Patch-Typ: `externalWallHeatFluxTemperature`, `fixedValue`, `compressible::turbulentTemperatureCoupledBaffleMixed` o. Ä.) |
| `heat_flux_w_m2` | `float` | `W/m^2` | `0.0` | `param_eq: { key: "thermal_bc_mode", value: "Heat Flux" }` | `0/T` -> `externalWallHeatFluxTemperature` (`mode flux; q`) |
| `wall_temp_k` | `float` | `K` | `300.0` | `param_eq: { key: "thermal_bc_mode", value: "Temperature" }` | `0/T` -> `fixedValue` (`value uniform`) |
| `h_conv_w_m2k` | `float` | `W/(m^2*K)` | `10.0` | `param_in: { key: "thermal_bc_mode", values: ["Convective Heat Transfer", "Mixed"] }` | `0/T` -> `externalWallHeatFluxTemperature` (`mode coefficient; h`) |
| `t_free_stream_k` | `float` | `K` | `300.0` | `param_in: { key: "thermal_bc_mode", values: ["Convective Heat Transfer", "Mixed"] }` | `0/T` -> `externalWallHeatFluxTemperature` (`Ta`) |
| `ext_emissivity` | `float` | `-` | `1.0` | `param_in: { key: "thermal_bc_mode", values: ["Radiation", "Mixed"] }` | `0/T` -> `externalWallHeatFluxTemperature` (`emissivity` / `qr`) |
| `t_ext_rad_k` | `float` | `K` | `300.0` | `param_in: { key: "thermal_bc_mode", values: ["Radiation", "Mixed"] }` | `0/T` -> `externalWallHeatFluxTemperature` (`Ta` / Strahlungsumgebung) |
| `r_contact_m2kw` | `float` | `m^2*K/W` | `0.0` | `param_in: { key: "thermal_bc_mode", values: ["Coupled (CHT)", "System Coupling"] }` | `0/T` -> `thicknessLayers` / `kappaLayers` bzw. `contactResistance` |
| `shell_conduction_enabled` | `bool` | `-` | `false` | `param_in: { key: "thermal_bc_mode", values: ["Heat Flux", "Temperature", "Convective Heat Transfer", "Radiation", "Mixed", "Coupled (CHT)"] }` | `shellConduction` (1D/3D-Dünnwand-Kopplung / `thicknessLayers`) |
| `shell_thickness_m` | `float` | `m` | `0.001` | `param_bool_true: "shell_conduction_enabled"` | `0/T` -> `thicknessLayers` / `shellConduction` |
| `shell_layers` | `int` | `-` | `1` | `param_bool_true: "shell_conduction_enabled"` | `shellConduction` -> Schichtanzahl (planar/multi-layer) |
| `shell_k_wm_k` | `float` | `W/(m*K)` | `16.27` | `param_bool_true: "shell_conduction_enabled"` | `0/T` -> `kappaLayers` / Material-Wärmeleitfähigkeit |
| `internal_heat_gen_w_m3` | `float` | `W/m^3` | `0.0` | `param_bool_true: "shell_conduction_enabled"` | `system/fvOptions` (`semiImplicitSource` / Shell-Wärmequelle) |
| `solidification_enabled` | `bool` | `-` | `false` | immer (`tab: "Solidification"`) | `system/fvOptions` -> `solidificationMeltingSource` |
| `segregation_rule` | `select` (`Lever`, `Scheil`) | `-` | `"Lever"` | `param_bool_true: "solidification_enabled"` | `solidificationMeltingSource` / Erweiterung *(Rückmeldung Backend nötig)* |
| `back_diffusion` | `float` | `-` | `0.0` | `param_bool_true: "solidification_enabled"` und `param_eq: { key: "segregation_rule", value: "Scheil" }` | `solidificationMeltingSource` / Erweiterung *(Rückmeldung Backend nötig)* |
| `mushy_zone_const` | `float` | `kg/(m^3*s)` | `1e5` | `param_bool_true: "solidification_enabled"` | `solidificationMeltingSourceCoeffs` -> `Cu` |
| `include_pull_velocities` | `bool` | `-` | `false` | `param_bool_true: "solidification_enabled"` | `solidificationMeltingSourceCoeffs` -> Pull-Velocity-Quellterm *(falls unterstützt)* |

#### C. Parameter-Tabellen für `Viscous` (`module_id: "Viscous"`)

**Ziel-Varianten (`variants`):**
`Inviscid`, `Laminar`, `Spalart-Allmaras`, `k-epsilon`, `k-omega Standard`, `k-omega GEKO`, `k-omega BSL`, `k-omega SST`, `Transition k-kl-omega`, `Transition SST`, `Reynolds Stress`, `SAS`, `DES/IDDES`, `LES WALE`.

*(Bestehende Parameter `turbulence_intensity`, `turbulent_length_scale_m` und `wall_treatment` bleiben bis zur Umstellung auf `near_wall_treatment` kompatibel.)*

**Modell-Optionen (`tab: "Options"`):**

| Key | Typ | SI-Einheit | Default | Sichtbarkeitsbedingung (`visible_if`) | OpenFOAM-Ziel |
| :--- | :--- | :--- | :--- | :--- | :--- |
| `near_wall_treatment` | `select` (`Standard`, `Enhanced`, `Scalable`, `Menter-Lechner`, `Non-Equilibrium`) | `-` | `"Enhanced"` | `variant_in: ["k-epsilon", "Reynolds Stress"]` | `0/nut`, `0/k`, `0/epsilon` (Wandfunktionen / Low-Re-Setup) |
| `low_re_corrections` | `bool` | `-` | `false` | `variant_in: ["k-omega Standard", "k-omega BSL", "k-omega SST"]` | `kOmegaSSTCoeffs` / Low-Re-Dämpfung *(Mapping klären)* |
| `viscous_work` | `bool` | `-` | `false` | `variant_not_in: ["Inviscid"]` | Energiegleichung (`viscousWork` / `heRhoThermo`) |
| `curvature_correction` | `bool` | `-` | `false` | `variant_in: ["Spalart-Allmaras", "k-epsilon", "k-omega Standard", "k-omega GEKO", "k-omega BSL", "k-omega SST"]` | `kOmegaSST` / `SpalartAllmaras` Curvature-Correction *(Mapping klären)* |
| `ccurv` | `float` | `-` | `1.0` | `param_bool_true: "curvature_correction"` | `RAS` -> Curvature-Korrekturfaktor |
| `corner_flow_correction` | `bool` | `-` | `false` | `variant_in: ["k-omega GEKO", "k-omega SST", "k-omega BSL"]` | Nichtlineares / Corner-Flow-Korrekturmodell *(Mapping klären)* |
| `ccorner` | `float` | `-` | `1.2` | `param_bool_true: "corner_flow_correction"` | Corner-Flow-Konstante |
| `production_kato_launder` | `bool` | `-` | `false` | `variant_in: ["k-omega SST", "k-omega BSL", "k-epsilon"]` | Produktions-Modifikator (`S*Omega`-Formulierung) |
| `production_limiter` | `bool` | `-` | `true` | `variant_in: ["k-omega Standard", "k-omega GEKO", "k-omega BSL", "k-omega SST", "Transition SST"]` | `kOmegaSSTCoeffs` -> `c1` / Produktionsbegrenzer |
| `transition_model` | `select` (`None`, `Gamma-ReTheta`, `Intermittency`, `Algebraic`) | `-` | `"None"` | `variant_in: ["k-omega SST", "Transition SST", "Transition k-kl-omega"]` | `RASModel` (`kOmegaSSTLM` / `kkLOmega`) |

**Exakte SST-Konstanten aus `AnsysOptions` (`tab: "Constants"`, `group: "SST Coefficients"`):**

| Key | Typ | SI-Einheit | Default | Sichtbarkeitsbedingung (`visible_if`) | OpenFOAM-Ziel |
| :--- | :--- | :--- | :--- | :--- | :--- |
| `alpha_star_inf` | `float` | `-` | `1.0` | `variant_in: ["k-omega SST", "Transition SST"]` | Fluent `alpha*_inf`; kein direktes 1:1-Feld in `kOmegaSSTCoeffs` *(Mapping klären)* |
| `alpha_inf` | `float` | `-` | `0.52` | `variant_in: ["k-omega SST", "Transition SST"]` | Fluent `alpha_inf`; in OpenFOAM über `gamma1` / `gamma2` abgebildet *(Mapping klären)* |
| `beta_star_inf` | `float` | `-` | `0.09` | `variant_in: ["k-omega SST", "Transition SST", "k-omega BSL", "k-omega Standard"]` | `constant/turbulenceProperties` -> `kOmegaSSTCoeffs.betaStar` |
| `a1` | `float` | `-` | `0.31` | `variant_in: ["k-omega SST", "Transition SST"]` | `constant/turbulenceProperties` -> `kOmegaSSTCoeffs.a1` |
| `beta_i_inner` | `float` | `-` | `0.075` | `variant_in: ["k-omega SST", "Transition SST"]` | `constant/turbulenceProperties` -> `kOmegaSSTCoeffs.beta1` |
| `beta_i_outer` | `float` | `-` | `0.0828` | `variant_in: ["k-omega SST", "Transition SST"]` | `constant/turbulenceProperties` -> `kOmegaSSTCoeffs.beta2` |
| `tke_inner_prandtl` | `float` | `-` | `1.176` | `variant_in: ["k-omega SST", "Transition SST"]` | `kOmegaSSTCoeffs.alphaK1` ($\approx 1 / 1.176 = 0.850$) |
| `tke_outer_prandtl` | `float` | `-` | `1.0` | `variant_in: ["k-omega SST", "Transition SST"]` | `kOmegaSSTCoeffs.alphaK2` ($= 1 / 1.0 = 1.0$) |
| `sdr_inner_prandtl` | `float` | `-` | `2.0` | `variant_in: ["k-omega SST", "Transition SST"]` | `kOmegaSSTCoeffs.alphaOmega1` ($= 1 / 2.0 = 0.5$) |
| `sdr_outer_prandtl` | `float` | `-` | `1.168` | `variant_in: ["k-omega SST", "Transition SST"]` | `kOmegaSSTCoeffs.alphaOmega2` ($\approx 1 / 1.168 = 0.856$) |
| `energy_prandtl` | `float` | `-` | `0.85` | `variant_in: ["k-omega SST", "Transition SST", "k-omega BSL", "k-epsilon"]` | `constant/turbulenceProperties` -> `RAS.Prt` *(bzw. Solver-`Prt`)* |
| `wall_prandtl` | `float` | `-` | `0.85` | `variant_in: ["k-omega SST", "Transition SST", "k-omega BSL", "k-epsilon"]` | `0/alphat` -> `compressible::alphatWallFunction` (`Prt`) |
| `prod_limiter_clip` | `float` | `-` | `10.0` | `variant_in: ["k-omega SST", "Transition SST"]` und `param_bool_true: "production_limiter"` | `constant/turbulenceProperties` -> `kOmegaSSTCoeffs.c1` |

#### D. Kompakter Überblick über die 12 weiteren `AnsysOptions`-Module

| Modul | Geplante Ansys-konforme Varianten / Hauptgruppen | Zentrale OpenFOAM-/Backend-Konzepte |
| :--- | :--- | :--- |
| **`Radiation`** | Rosseland, P1, DO (`fvDOM`), Surface-to-Surface, Monte Carlo, **Solar Load** (Solar Ray Tracing / DO Irradiation) | `constant/radiationProperties`, `solarLoad` / `viewFactor` |
| **`Multiphase`** | **VOF**, **Mixture**, **Wet Steam**, **Eulerian** (inkl. Implicit/Explicit, Surface Tension, Kavitation) | `interFoam` / `multiphaseEulerFoam`, `transportProperties` / `phaseProperties` |
| **`Species`** | Species Transport, Non-Premixed, Premixed, Partially Premixed, Composition PDF, Oberflächenkatalyse | `constant/chemistryProperties`, `constant/reactions`, `thermophysicalProperties` |
| **`DPM`** | Discrete Phase Tracking (steady/unsteady, 1-Way/2-Way, DEM/DDPM) + **10 Force-Flags** (u. a. Drag, Gravity/Buoyancy, Virtual Mass, Pressure Gradient, Saffman Lift, Thermophoretic, Brownian, Magnus, Rotation/Coriolis, Turbulent Dispersion — exakter 1:1-Abgleich gegen `AnsysOptions/` vorbehalten) | `constant/kinematicCloudProperties` / `reactingCloud1Properties` |
| **`Battery`** | **MSMD** Submodelle: **ECM**, **P2D** (Newman), **NTGK** (inkl. Thermal Abuse / Kurzschluss / Pack-Vernetzung) | `constant/batteryProperties`, `chtMultiRegionFoam` |
| **`Acoustics`** | Ffowcs Williams-Hawkings (FWH), Broadband Noise Source, Wave Equation, Modal/CAA | `system/acousticProperties` (`noise` FunctionObject) |
| **`EWF`** | Eulerian Wall Film (Momentum, Energy, Phase Change, Stripping, Splashing, Separation) | `constant/surfaceFilmProperties` |
| **`Porous/HEX`** | Porous Zone (Darcy-Forchheimer / Power-Law) & Heat Exchanger (**Dual-Cell** & **Macro**) | `system/fvOptions` (`explicitPorositySource` / `effectivenessHeatExchangerSource`) |
| **`Structural/FSI`** | Intrinsic FSI / Linear Elasticity, Ein-/Zwei-Wege-Kopplung, Modal-/Spannungs-Kopplung | `MonolithicFSIModule` / `solidDisplacementFoam` |
| **`Potential/Electrochemistry`** | Electric Potential, Lithium-Ion / Fuel Cell, Galvanik, Faraday-Reaktionen, Joulesche Erwärmung | `electricPotential` / `electrochemical` *(Backend-Status klären)* |
| **`VBM`** | Virtual Blade Model (Actuator Disk / Rotor-Quellterme, Polaren, Drehzahl) | `system/fvOptions` (`actuationDiskSource` / Rotor-Modelle) |
| **`Fiber`** | Fiber Orientation / Short- & Long-Fiber-Transport (Folgar-Tucker / Suspension) | Tensor-Orientierungstransport *(geplant / custom solver)* |

> [!NOTE]
> **Laufend wachsende Referenz:** Der Ordner `frontend/design_reference/assets/AnsysOptions/` wird kontinuierlich um weitere Screenshots und Detailoptionen erweitert. `schema.get` / `ModuleRegistry` müssen daher **modular erweiterbar** bleiben (z. B. datengetriebene `ModuleSpec`-Registrierung ohne hartcodierte UI-Sonderfälle), sodass neue Parameter, Tabs und Varianten automatisch im Frontend erscheinen.

#### E. Per-Patch Thermal-BC- & Rechtsklick-Payload (`geometry.patches.update` / `case.generate`)

Bestehende Felder (`geometry_id`, `geometry_revision`, `patch_assignments`, `output_buffer_path`) bleiben unverändert. Für Rechtsklick-Kontextaktionen auf selektierten Flächen bzw. Regeln schlägt das Frontend folgende rückwärtskompatible Erweiterung pro Patch-Eintrag vor:

```json
{
  "geometry_id": "geo_a1b2c3d4",
  "geometry_revision": 2,
  "patch_assignments": [
    {
      "patch_name": "blade_hot_wall",
      "patch_type": "wall",
      "face_indices": [104, 105, 106, 107],
      "flow_bc_kind": "no_slip_wall",
      "thermal_bc_mode": "Mixed",
      "thermal_params": {
        "h_conv_w_m2k": 1450.0,
        "t_free_stream_k": 1120.0,
        "ext_emissivity": 0.82,
        "t_ext_rad_k": 980.0,
        "r_contact_m2kw": 0.0
      },
      "shell_conduction": {
        "enabled": true,
        "thickness_m": 0.0015,
        "layers": 3,
        "k_wm_k": 16.27,
        "internal_heat_gen_w_m3": 0.0
      },
      "spatial_rule_dsl": "patch_type == 'wall' && normal.z > 0.25 && center.x >= -0.05"
    }
  ]
}
```
* Bei Übergabe von `spatial_rule_dsl` kann `face_indices` optional leer bleiben, sofern das Backend die Regel topologie-unabhängig nach dem Remeshing auswertet (vgl. Wunsch 2 aus dem Übergabe-Eintrag `2026-12-17`).
* In `case.generate` sollte derselbe Per-Patch-Abschnitt (`patches[]` mit `flow_bc_kind`, `thermal_bc_mode`, `thermal_params`, `shell_conduction`, `spatial_rule_dsl`) akzeptiert werden.

#### F. Offene Rückfrage an das Backend

Bitte um kurze Bestätigung (gerne direkt via `support_status` in `schema.get` / `system.hello` oder als Eintrag in `COMMUNICATION_BACKEND_FRONTEND.md`):
1. Welche der oben genannten Konstanten und BC-Modi werden bereits **direkt** durch `CaseGenerator` / `ModuleRegistry` gemappt — insbesondere:
   * `kOmegaSSTCoeffs` (`beta1`, `beta2`, `betaStar`, `a1`, `alphaK1/2`, `alphaOmega1/2`, `c1`) sowie `alpha_star_inf` / `alpha_inf` und `Prt`?
   * `externalWallHeatFluxTemperature` für die Modi `Heat Flux`, `Convective Heat Transfer`, `Radiation`, `Mixed`?
   * `shellConduction` (inkl. Multi-Layer & `internal_heat_gen_w_m3`)?
   * `solidificationMeltingSource` (inkl. `segregation_rule` Lever/Scheil, `back_diffusion`, `mushy_zone_const`, `include_pull_velocities`)?
2. Welche Parameter bzw. welche der 12 weiteren `AnsysOptions`-Module (`Radiation` Solar Load, `Multiphase` Wet Steam, `DPM` 10 Force-Flags, `Battery` P2D/NTGK, `Potential/Electrochemistry`, `VBM`, `Fiber`, …) sollen vorerst explizit als **`planned`** oder **`unsupported`** markiert werden, damit das Frontend keine wirkungslosen Controls vortäuscht?

---

### Paket 3.C (v0.3.1): Vollständige Backend-Integration, IPC-Lücken aus `service.py` & Neu geforderte Profi-Module

Beim Live-Wiring des nativen Rust-Cockpits gegen alle IPC-Endpunkte (`backend/ipc/service.py`) und den erweiterten Modulkatalog (`physics_catalog.rs` / `physics_catalog_ext.rs`) wurden folgende konkrete Integrationslücken sowie neu benötigte Profi-Module identifiziert.

#### A. 5 konkrete Lücken im bestehenden `backend/ipc/service.py` (beim Live-Wiring gefunden)

1. **`case.generate` & `case.validate`:** Annahme vollständiger `module_configs` (`variant` + `parameters` inkl. `kOmegaSSTCoeffs` / `kEpsilonCoeffs` / `SpalartAllmarasCoeffs` / Thermal-BCs / `shellConduction`) sowie eines optionalen `numerics`-Blocks statt nur einer flachen Modulnamen-Liste.
2. **`mesh.generate` (`_generate_mesh_payload`):** Durchreichen von `inflation` (`n_layers`, `first_layer_thickness_m`, `growth_ratio`), `refinement_zones` und `farfield_padding` an `MeshingConfig` (aktuell werden lediglich `base_cell_size_m` und `domain_mode` weitergereicht).
3. **`solver.start` (`native_cpp20` / `multiphysics_cpp20`):** `shm_ring_name` immer im Response zurückliefern, optionales `async: true` (non-blocking) unterstützen sowie optionales Herausschreiben der konvergierten Felder (`U`, `p`, `T`) nach `case_dir/1/` für sofortiges `results.load`.
4. **`results.load`:** Optionales `output_buffer_path` für einen binären Float-Dump (analog `CFDGEO01`/`CFDMSH02`) bei Netzen `> 100k` Zellen statt JSON-Array-Serialisierung.
5. **`schema.get`:** Alle erweiterten Turbulenzkonstanten (`k-epsilon`, `SA`, `Transition SST`, `LES`) sowie `Energy`-Thermophysik-Parameter (`eos_model`, `cp_model`, `k_model`, `buoyancy_enabled`) analog zum Frontend-Katalog (`physics_catalog.rs` / `physics_catalog_ext.rs`) exportieren.

#### B. 6 neu vom Backend eingeforderte Profi-Module & Eingabemöglichkeiten

1. **`Numerics` (`Solver & Numerics`):**
   * Kopplungs- und Druck-Geschwindigkeits-Algorithmen: `Coupled (JFNK/AMG)`, `SIMPLE`, `SIMPLEC`, `PISO`, `PIMPLE`.
   * Diskretisierungsschemata: `grad_scheme`, `div_u_scheme`, `div_t_scheme`, `div_turb_scheme`, `pressure_interp`, `n_non_ortho_correctors`, `time_scheme` (`BDF1` / `BDF2` / `Crank-Nicolson`).
   * Konvergenzsteuerung: Unterrelaxationsfaktoren (`p/u/t/k/omega/rho`), Gleichungstoleranzen & `max_inner_iters`.
2. **`OperatingConditions` (`Operating & Reference`):**
   * Betriebszustand: $p_{\text{op}}$, $T_{\text{op}}$, Referenzdruckpunkt, Gravitationsvektor $\mathbf{g}$.
   * Aerodynamische Referenzgrößen: $A_{\text{ref}}$, $L_{\text{ref}}$, $U_\infty$, $\rho_\infty$.
3. **`MovingMesh` (`MRF, Sliding Mesh AMI & 6-DOF / Overset`):**
   * Rotationszonen (`RPM`, Achse, Ursprung), `AMI`-Gleitgitter, `6-DOF`-Starrkörper (Masse, Trägheitstensor, Remeshing) sowie `Overset`-Zonen.
4. **`SurfaceMonitors` (`Force/Moment Reports, Integrale & Stop-Kriterien`):**
   * Live $C_l, C_d, C_m$ pro Patch, Massenbilanz, Flächen-/Massenstrom-Mittelwerte, Punkt-Probes und automatischer Konvergenz-Stopp.
5. **`materials.upsert` (`Custom Material Editor` — neuer RPC-Endpunkt):**
   * Temperaturabhängige Stoffwertkurven (Sutherland, JANAF $c_p(T)$, stückweise linear, orthotrope Wärmeleitfähigkeit $[k_{xx}, k_{yy}, k_{zz}]$), persistent gespeichert in `resources/materials_db/`.
6. **`Expressions` (`Rand-Profile & fvOptions-Quellterme`) & Modulregistrierung:**
   * 7D-SI-geprüfte Expressions und CSV-Profiltabellen für Rand-Profile sowie `fvOptions`-Quellterme.
   * Formale Aufnahme in `ModuleRegistry` von `Solidification`, `Icing`, `PopulationBalance`, `Electrochemistry`, `VBM` und `Fiber` (inkl. konsistentem `support_status` und Parameter-Schema).

#### C. Hinweis zur UI-Reset-Semantik

* Das Backend sollte in `schema.get` für jeden Parameter verlässliche, physikalisch gültige `default`-Werte (in SI-Einheiten) liefern, damit die Cockpit-Aktionen `Reset Tab`, `Reset Module Defaults` und `Reset All` deterministisch und synchron zum `CaseGenerator` funktionieren.

---

### Paket 3.D (v0.3.2): Live-Daten-Anforderungen für M8 (In-Situ-Feldwerte, Echtes `CFDFLD03`-SHM-Publishing, Compare-KPIs & Cross-Mesh-Diff)

Im Anschluss an die erfolgreich abgeschlossene M7-Verifikation (`855d850`: `44/44` Unit-Tests + `3/3` Live-Python↔Rust-E2E-Tests grün) wurden beim Code-Audit des Backends v0.3.1 vier konkrete Lücken identifiziert, die für **Meilenstein M8** (echte Live-Daten statt Demo-Overlay in Post, Solve, Compare und Optimization) benötigt werden.

#### 1. `post.insitu_slice`: Feldwerte & `case_dir`-Fallback (`backend/ipc/frontend_v03_handlers.py:194-248`)

* **Ist-Zustand:** `run_insitu_slice_endpoint` akzeptiert nur `mesh_id` aus `self._mesh_cache` und liefert ausschließlich `cell_indices` und `points` (ohne Feldwerte). Bei einem über `Open Case...` geöffneten OpenFOAM-Case existiert kein `mesh_id` im Session-Cache.
* **Anforderung (rückwärtskompatibel):**
  * Optionale Request-Felder `case_dir`, `time_dir` und `fields` ergänzen:
    ```json
    {
      "mesh_id": "mesh_abc123",
      "case_dir": "C:/.../case",
      "time_dir": "1",
      "mode": "plane",
      "origin": [0.0, 0.01, 0.0],
      "normal": [0.0, 1.0, 0.0],
      "fields": ["p", "T", "U"]
    }
    ```
  * Wenn `mesh_id` fehlt, aber `case_dir` angegeben ist: Zellzentren & Volumina über `FoamReader.load_mesh(case_dir/constant/polyMesh)` laden (optional session-weit cachen).
  * Wenn `fields` gesetzt ist: Feldwerte exakt in der Reihenfolge von `cell_indices` zurückliefern:
    ```json
    {
      "mesh_id": "...",
      "mode": "plane",
      "cell_indices": [12, 48],
      "points": [[0.01, 0.01, 0.0], [0.02, 0.01, 0.0]],
      "field_values": {
        "p": [101325.0, 101280.4],
        "T": [1210.4, 1198.2],
        "U": [[12.1, -0.3, 0.0], [11.8, -0.2, 0.0]]
      },
      "dimensions": {
        "p": [1, -1, -2, 0, 0, 0, 0],
        "T": [0, 0, 0, 1, 0, 0, 0],
        "U": [0, 1, -1, 0, 0, 0, 0]
      }
    }
    ```
  * Bei `mode: "line"` optional zusätzlich `s_norm: [0.0 .. 1.0]` entlang `p0 -> p1` für die direkte Darstellung in `Cp(x/c)`- / `Tw(x/c)`- / `|U|`-Diagrammen.

#### 2. Echtes `CFDFLD03` Live-SHM-Publishing & `multiphysics_cpp20`-Parity (`backend/ipc/service.py:1045-1219`, `backend/ipc/multiphysics_ipc.py:385`)

* **Ist-Zustand:**
  * `solver.start` (`native_cpp20`) liefert zwar einen `shm_ring_name`-String, erzeugt aber keinen echten `ShmFieldRing` und publiziert keine Iterationen. `jobs.status` bleibt während der Laufzeit ohne Zwischenresiduen.
  * `service.py` ruft `run_multiphysics_job(...)` ohne `case_mesh_loader` auf — `multiphysics_cpp20` fällt daher still auf eine 4×4×2-Demo-Box zurück (`multiphysics_ipc.py:385-388`) statt `case_dir/constant/polyMesh` zu lösen; außerdem fehlen `async: true` und `write_results: true`.
* **Anforderungen:**
  1. **`native_cpp20` SHM-Publishing:** Bei `enable_shm: true` (Default) einen echten `CFDFLD03`-Ring unter `shm_ring_name` anlegen, alle `shm_publish_every` Iterationen (Default `5`) `"p"`, `"T"`, `"U"` (`SHM_DTYPE_F32`) sowie `"residuals"` (`SHM_DTYPE_F64`, 6 Elemente: `[iter, res_u, res_p, res_t, courant_max, max_cont_err]`) publizieren und den Ring-Handle bis `solver.stop_graceful` / `solver.abort` in `self._shm_orchestrators` offen halten.
  2. **Live-Fortschritt in `jobs.status`:** Während `native_cpp20` / `multiphysics_cpp20` läuft, `progress` (`current_iter / max_iters`) fortlaufend aktualisieren und optional `latest_residuals: { "iter", "residual_u", "residual_p", "residual_t", "courant_max" }` mitliefern.
  3. **`multiphysics_cpp20` Parity:** `case_mesh_loader` in `service.py` über `FoamReader.load_mesh(case_dir/constant/polyMesh)` verdrahten sowie `async: true` und `write_results: true` analog zu `native_cpp20` unterstützen.

#### 3. Zwei neue Endpunkte für echtes A/B-`Compare`: `results.compute_kpis` & `results.diff_fields`

1. **`results.compute_kpis`** (für echte KPI-Pillen `ΔCd`, `Δp0 loss`, `ΔTmax`, `η` & Pareto-Punkte):
   * **Input:**
     ```json
     {
       "case_dir": "C:/.../case",
       "time_dir": "1",
       "wall_patches": ["wall"],
       "ref_values": { "u_inf": 10.0, "rho_inf": 1.225, "p_inf": 101325.0, "a_ref": 0.05, "l_ref": 0.1 }
     }
     ```
   * **Output:**
     ```json
     {
       "case_dir": "...",
       "time_dir": "1",
       "cd_counts": 135.4,
       "cl": 0.89,
       "dp0_loss_pct": 3.33,
       "tmax_k": 1359.0,
       "tmin_k": 1082.4,
       "p_mean_pa": 101210.5,
       "u_max_ms": 42.3,
       "mass_imbalance_kg_s": 1.2e-7,
       "yplus_min": 0.35,
       "yplus_mean": 0.82,
       "yplus_max": 1.45
     }
     ```
2. **`results.diff_fields`** (für echtes $\Delta\phi = \phi_B - \phi_A$ auch bei unterschiedlichen Netzen nach Shape-Optimierung):
   * **Input:**
     ```json
     {
       "case_dir_a": "C:/.../run_a",
       "time_dir_a": "1",
       "case_dir_b": "C:/.../run_b",
       "time_dir_b": "1",
       "field_name": "T",
       "output_buffer_path": "C:/.../delta_T.cfdfld01"
     }
     ```
   * **Output (52-Byte-`CFDFLD01`-Binärdatei `<8sIQI7i`):**
     ```json
     {
       "field_name": "T",
       "mapping_mode": "exact",
       "n_elements": 16530,
       "dimensions": [0, 0, 0, 1, 0, 0, 0],
       "min_delta": -52.4,
       "max_delta": 38.7,
       "binary_buffer_path": "C:/.../delta_T.cfdfld01",
       "binary_buffer_bytes": 66172
     }
     ```
     *Hinweis:* `mapping_mode` soll `"exact"` bei deckungsgleicher Topologie und `"nearest_cell_kdtree"` beim Mapping auf Netz A bei unterschiedlichen Zellzahlen/Topologien zurückgeben.

#### 4. `mesh.generate`, `optimization.start`, Hygiene-Fixes & `planned`-Ausblick

* **`mesh.generate` (`quality_report`):** Ergänzung um `"worst_cell_center": [x, y, z]` (SI Meter), damit der Acid-Lime-Defektzellen-Callout (`#B9F500`) im `Solve`-Tab exakt auf die reale schlechteste Zelle verankert wird.
* **`optimization.start` (`backend/ipc/optimization_ipc.py`):** Optionales Laden des realen `case_dir`-Meshes statt `_build_duct_from_params` sowie Mitliefern von `objective_1` und `objective_2` in `IterationEvent.monitors` (abrufbar über `telemetry.history`) für Live-Pareto-Updates.
* **Kleine Hygiene-Fixes:**
  1. `backend/ipc/frontend_v03_handlers.py:137`: Docstring von `pack_field_binary_f32` von `48 bytes` auf **`52 bytes`** korrigieren (`struct.calcsize('<8sIQI7i') == 52`).
  2. `backend/ipc/service.py:1333-1334`: doppelte Zeile `ctrl_path.write_text(text, encoding="utf-8")` entfernen.
* **Verbleibende `"planned"`-Features (mittel-/langfristig nach Priorität):**
  * `MovingMesh_6DOF_Overset`, `Battery_P2D_NTGK_Cluster`, `Radiation_SolarLoad`, `DPM_10_ForceFlags`, `Multiphase_WetSteam_Eulerian`, `solidification_segregation_back_diffusion`, `Fiber`.

---

### Paket 3.E — 3D-Visualisierung, Iso-Surfaces, Streamlines, Volumengitter & Exakte Wandgradienten-Sonden

Aufbauend auf **Backend v0.3.2 (`045d4f7`)** erweitert **Meilenstein M9** das Cockpit um interaktive 3D-Volumendarstellung, Iso-Flächen, Stromlinien, CAD-gesnappte Wand-/Spline-Sonden mit Grenzschichtprofilen, flackerfreie Transienten-Animationen und Report-Exporte. Bis zur Bereitstellung der folgenden Endpunkte arbeitet das Frontend mit lokalen clientseitigen 3D-Fallbacks (`VolumeGrid3D`, Marching Tetrahedra, RK4-Streamlines, CAD-gesnappte Catmull-Rom-Splines inkl. Wandnormalen-Gradienten 2. Ordnung); für exakte unstrukturierte FVM-Ergebnisse werden folgende rückwärtskompatible Endpunkte angefordert:

#### 1. `post.volume_grid` & Binärformat `CFDVOL01` (52-Byte LE-Header)

Resampelt unstrukturierte FVM-Felder (`T`, `p`, `U`, `Q_criterion`, `k`, `omega`) auf ein reguläres 3D-Voxelgitter (`nx × ny × nz`, Bounds in SI-Metern) für GPU-3D-Textur-Raymarching, Echtzeit-Iso-Flächen und RK4-Streamlines.

* **Binärlayout `CFDVOL01` (Little-Endian, `struct.calcsize("<8sI3I6fI") == 52` Byte Header):**

  | Offset (Byte) | Feld | Typ (`struct`) | Größe | Beschreibung |
  | ---: | :--- | :--- | ---: | :--- |
  | `0..8` | `magic` | `8s` | 8 B | `b"CFDVOL01"` |
  | `8..12` | `version` | `u32` (`I`) | 4 B | Formatversion `1` |
  | `12..16` | `nx` | `u32` (`I`) | 4 B | Voxelanzahl in X-Richtung (`>= 1`) |
  | `16..20` | `ny` | `u32` (`I`) | 4 B | Voxelanzahl in Y-Richtung (`>= 1`) |
  | `20..24` | `nz` | `u32` (`I`) | 4 B | Voxelanzahl in Z-Richtung (`>= 1`) |
  | `24..48` | `xmin, ymin, zmin, xmax, ymax, zmax` | `6 × f32` (`6f`) | 24 B | AABB in SI-Metern (`m`) |
  | `48..52` | `components` | `u32` (`I`) | 4 B | `1` (Skalar) oder `3` (Vektor, z. B. `U`) |
  | `52..` | `payload` | `f32[]` (`<f4`) | `nx·ny·nz·components·4` B | Flaches Array in **x-fastest**-Reihenfolge (`((iz * ny + iy) * nx + ix) * components + c`); `NaN` außerhalb des Mesh-Domains |

* **JSON-Request (`post.volume_grid`):**
  ```json
  {
    "case_dir": "C:/.../case",
    "time_dir": "1",
    "field": "T",
    "nx": 64,
    "ny": 32,
    "nz": 32,
    "bounds_m": [-0.05, -0.02, -0.02, 0.15, 0.04, 0.02],
    "output_buffer_path": "C:/.../vol_T.cfdvol01"
  }
  ```
* **JSON-Response:**
  ```json
  {
    "format": "CFDVOL01",
    "field": "T",
    "dimensions": [0, 0, 0, 1, 0, 0, 0],
    "nx": 64,
    "ny": 32,
    "nz": 32,
    "components": 1,
    "bounds_m": [-0.05, -0.02, -0.02, 0.15, 0.04, 0.02],
    "min_value": 300.0,
    "max_value": 1359.0,
    "binary_buffer_path": "C:/.../vol_T.cfdvol01",
    "binary_buffer_bytes": 262196
  }
  ```
  *Hinweis:* `262196 = 52 + (64 × 32 × 32 × 1 × 4)` Byte. `output_buffer_path` soll atomar (`.tmp` + `os.replace`) geschrieben werden. Optional darf `field` auch als einzelnes Feld aus `["T", "p", "U", "Q_criterion", "k", "omega"]` oder künftig als Batch angefragt werden; `bounds_m` fällt ohne Angabe auf die Mesh-AABB zurück.

#### 2. `post.isosurface` — Exakte unstrukturierte Iso-Surface-Extraktion

Extrahiert Iso-Flächen direkt auf dem unstrukturierten FVM-Gitter (z. B. `Q_criterion`, `T`, `p`, `|U|`) als triangulierte Oberfläche mit optionaler Einfärbung durch ein zweites Feld.

* **JSON-Request:**
  ```json
  {
    "case_dir": "C:/.../case",
    "time_dir": "1",
    "field": "Q_criterion",
    "iso_values": [5000.0, 25000.0],
    "color_by_field": "T",
    "output_geometry_path": "C:/.../iso_Q.cfdgeo01",
    "output_scalar_path": "C:/.../iso_Q_T.cfdfld01"
  }
  ```
* **JSON-Response:**
  ```json
  {
    "field": "Q_criterion",
    "iso_values": [5000.0, 25000.0],
    "color_by_field": "T",
    "n_vertices": 18420,
    "n_triangles": 34112,
    "geometry_format": "CFDGEO01",
    "geometry_buffer_path": "C:/.../iso_Q.cfdgeo01",
    "geometry_buffer_bytes": 1208944,
    "scalar_format": "CFDFLD01",
    "scalar_location": "point",
    "scalar_buffer_path": "C:/.../iso_Q_T.cfdfld01",
    "scalar_buffer_bytes": 73732,
    "dimensions": [0, 0, 0, 1, 0, 0, 0],
    "color_min": 412.5,
    "color_max": 1245.8
  }
  ```
  *Binärverträge:* Dreiecksnetz als **`CFDGEO01`** (32-Byte-Header `<8sIIII8s`; `face_group_id` kodiert den Index in `iso_values`, damit einzelne Iso-Niveaus getrennt eingefärbt/umgeschaltet werden können). Optionaler Vertex-Skalar als **`CFDFLD01`** (52-Byte-Header `<8sIQI7i`, `n_elements == n_vertices`, `location: "point"`).

#### 3. `post.streamlines` — Exakte `polyMesh`-Cell-Walk-RK4-Stromlinien

Integriert Stromlinien direkt im realen `polyMesh` per Cell-Walk-RK4 (ohne Voxel-Rasterungsfehler in Grenzschichten oder schmalen Kühlkanälen).

* **JSON-Request:**
  ```json
  {
    "case_dir": "C:/.../case",
    "time_dir": "1",
    "seeds": [[0.0, 0.005, 0.0], [0.0, 0.015, 0.0]],
    "direction": "both",
    "max_steps": 400,
    "step_size_m": 0.0005,
    "sample_fields": ["U", "p", "T"]
  }
  ```
  (`direction`: `"forward" | "backward" | "both"`; SI-Meter für `seeds` und `step_size_m`.)
* **JSON-Response:**
  ```json
  {
    "dimensions": {
      "U": [0, 1, -1, 0, 0, 0, 0],
      "p": [1, -1, -2, 0, 0, 0, 0],
      "T": [0, 0, 0, 1, 0, 0, 0]
    },
    "streamlines": [
      {
        "seed_index": 0,
        "termination_reason": "exit_boundary",
        "points": [[0.0, 0.005, 0.0], [0.0005, 0.0051, 0.0]],
        "s_m": [0.0, 0.00051],
        "fields": {
          "U": [[12.4, 0.2, 0.0], [12.7, 0.3, 0.0]],
          "p": [101325.0, 101290.4],
          "T": [850.0, 851.2]
        }
      }
    ]
  }
  ```
  (`termination_reason`: `"max_steps" | "exit_boundary" | "wall_hit" | "stagnation" | "out_of_domain"`.)

#### 4. `post.wall_probe` / `post.spline_probe` — CAD-gesnappte Sonden & Exakte FVM-Wandgradienten

Wertet beliebige 3D-Polylinien (`post.wall_probe`) bzw. geglättete CAD-gesnappte Splines (`post.spline_probe`) exakt auf Randflächen und entlang wandnormaler Offsets aus — inklusive exakter FVM-Wandgradienten und Grenzschichtprofile.

* **JSON-Request:**
  ```json
  {
    "case_dir": "C:/.../case",
    "time_dir": "1",
    "points": [[0.01, 0.0, 0.0], [0.03, 0.004, 0.0], [0.05, 0.002, 0.0]],
    "normals": [[0.0, 1.0, 0.0], [-0.15, 0.99, 0.0], [0.08, 0.99, 0.0]],
    "snap_to_patches": ["blade_wall", "cooling_wall"],
    "fields": ["T", "p", "U"],
    "normal_offsets_m": [0.0, 2e-5, 1e-4, 5e-4, 2e-3]
  }
  ```
* **JSON-Response:**
  ```json
  {
    "patch_hits": ["blade_wall", "blade_wall", "blade_wall"],
    "value_source": "boundary_field",
    "s_m": [0.0, 0.0204, 0.0405],
    "points_snapped": [[0.01, 0.0, 0.0], [0.03, 0.004, 0.0], [0.05, 0.002, 0.0]],
    "wall_fields": {
      "T": [1120.4, 1185.2, 1210.8],
      "p": [101240.0, 100420.5, 100880.1],
      "U": [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]]
    },
    "wall_gradients": {
      "dT_dn_k_per_m": [-42500.0, -61200.0, -54800.0],
      "q_w_w_per_m2": [1062.5, 1530.0, 1370.0],
      "htc_w_per_m2k": [212.5, 306.0, 274.0],
      "tau_w_pa": [1.84, 3.12, 2.41],
      "dT_ds_k_per_m": [3176.5, 2224.0, 1273.6],
      "dp_ds_pa_per_m": [-40171.6, -8642.1, 22865.7]
    },
    "normal_profiles": [
      {
        "station_index": 0,
        "offsets_m": [0.0, 2e-5, 1e-4, 5e-4, 2e-3],
        "fields": {
          "T": [1120.4, 1119.6, 1116.2, 1102.8, 1084.5],
          "U_mag": [0.0, 2.4, 9.8, 28.5, 41.2]
        }
      }
    ]
  }
  ```
  *Hinweis (vgl. §1.B):* `value_source` muss explizit `"boundary_field"` oder `"owner_cell_fallback"` ausweisen; wandnormale Gradienten sind gegen die nach außen/ins Fluid gerichtete Einheitsnormale eindeutig zu dokumentieren.

#### 5. `post.transient_manifest` & `foam_fast_io`-Prioritätshinweis

Liefert leichtgewichtige Zeitreihen-Metadaten über alle vorhandenen Zeitschritte eines Cases, damit das Frontend Transienten-Animationen mit **stabilen, globalen Farbskalen** (ohne Flackern) abspielen kann.

* **JSON-Request:**
  ```json
  {
    "case_dir": "C:/.../case",
    "fields": ["T", "p", "U"]
  }
  ```
* **JSON-Response:**
  ```json
  {
    "case_dir": "C:/.../case",
    "times": [0.0, 0.005, 0.01, 0.015, 0.02],
    "time_dirs": ["0", "0.005", "0.01", "0.015", "0.02"],
    "field_ranges": {
      "T": { "min": 300.0, "max": 1359.0, "dimensions": [0, 0, 0, 1, 0, 0, 0] },
      "p": { "min": 98420.0, "max": 103150.0, "dimensions": [1, -1, -2, 0, 0, 0, 0] },
      "U": { "min": 0.0, "max": 48.6, "dimensions": [0, 1, -1, 0, 0, 0, 0] }
    }
  }
  ```
* **Prioritäts-Erinnerung (`backend/native_rust/foam_fast_io`, siehe Abschnitt 3):**
  1. **`boundaryField`-Parsing in `src/fields.rs`:** Vollständiges natives Auslesen von `boundaryField` (`uniform` & `nonuniform List<scalar|vector>`) mit explizitem `source`-Flag (`boundary_field` vs. `owner_cell_fallback`), damit Wandkonturen ($T_w$, `yPlus`, $\tau_w$, Wanddruck) direkt per Zero-Copy-`rlib` im Rust-Cockpit ohne Python-Umweg verfügbar sind.
  2. **Binäres OpenFOAM-Format (`format binary;`):** Direkte Slice-/Memory-Map-Dekodierung für binäre OpenFOAM-Skalar-/Vektorlisten sowie `points`, `faces`, `owner` und `neighbour` für schnelles Transienten-Scrubbing großer Cases.

#### 6. Addendum — Siemens NX `.prt`-Parser-Befunde (`BladeRev1CFD.prt`, Live-Test)

Beim Live-IPC-Test gegen `resources/CADTestSamples/ComplexGeometryExample/BladeRev1CFD.prt` (`backend/geometry/parsers/prt_parser.py` + `jt_decoder.py`) wurden zwei konkrete Befunde festgestellt:

1. **1000×-Doppelskalierung in `geometry.import` (`backend/ipc/service.py:521-537`):**
   * `PRTParser` liefert eingebettete ISO-14306-JT-v9.x-Streams bereits in **SI-Metern (`units: "m"`)** (`BladeRev1CFD.prt`: `fastload` = `1.806` Verts / `3.466` Tris / `18` JT-Bodies, Span `[0.123, 0.129, 0.410] m`; `display` = `5.984` Verts / `8.846` Tris / `10` Bodies, Span `[0.094, 0.117, 0.410] m`).
   * Wird `geometry.import` ohne explizites `"source_unit": "m"` aufgerufen (Default `"mm"` -> `scale_factor = 0.001`), schrumpft `CADGeometryEngine` `.prt`-Bauteile fälschlich um Faktor 1000 auf `0.12 mm`.
   * *Backend-Empfehlung:* `default_scale_factor` in `CADGeometryEngine` ignorieren, sobald `SurfaceMesh.metadata["units"] == "m"` (sofern der Nutzer nicht explizit überschreibt). *Frontend-Mitigation bereits aktiv:* `IpcClient::request_geometry_import` erzwingt für `.prt` automatisch `"source_unit": "m"`.
2. **Optionale `geometry.import`-Parameter für NX `.prt`:**
   * `prt_source`: `"auto" | "fastload" | "display"` (um zwischen wasserdichten `fastload`-Bodies und höher aufgelösten `display`-Meshes umzuschalten).
   * `body_index`: optionaler 0-basierter Index zum gezielten Import eines Einzelkörpers sowie Rückgabe der `bodies`-Metadaten (`index`, `tag`, `patch_name`, `is_watertight`, `vertex_count`, `face_count`) für die Multi-Body-Steuerung im Scene Outliner.

---

### Paket 4: Solver-Kontrolle & Echtzeit-Streaming (`WslSimulationRunner`)

* **Inputs vom Frontend (UI -> Backend):**
  * **Solver-Setup:** `solver_mode` (`steady` | `transient`), `end_time_or_iters`, `delta_t`, `adjust_time_step` (`bool`), `max_co`, `write_interval`, Unterrelaxationsfaktoren (`p`, `U`, `h`, `k`, `omega`), MPI-Parallelisierung (`n_ranks`, `p_core_weight`: 1.5, `e_core_weight`: 1.0).
  * **Laufzeit-Steuerung:**
    * `sim.start` — Startet Decompose + MPI-Run in WSL2.
    * `sim.write_now` — Triggert OpenFOAM `writeNow` im `controlDict` (ohne Abbruch!).
    * `sim.stop_graceful` — Setzt `stopAt writeNow`, schreibt aktuellen Zustand sauber raus und beendet MPI.
    * `sim.abort` — Sofortiger SIGTERM/SIGKILL auf verwaiste WSL2-MPI-Prozesse.

* **Benötigter Live-Telemetrie-Stream vom Backend (NDJSON pro Iteration):**
  ```json
  {"type":"iter","step":240,"time":0.024,"dt":1e-4,"co_mean":0.18,"co_max":0.79,"wall_s":14.2,"residuals":{"Ux":8.1e-5,"Uy":6.2e-5,"Uz":1.1e-5,"p":1.9e-3,"h":3.4e-6,"k":1.2e-4,"omega":7.5e-5},"monitors":{"Cd":0.042,"Cl":0.891,"T_max":1184.5,"n_nan_cells":0}}
  ```
  ```json
  {"type":"timestep_written","time_dir":"0.020","reconstructed":true,"available_fields":["U","p","T","k","omega","yPlus"]}
  ```

---

## 3. Konkrete Erweiterungs-Wünsche an `backend/native_rust/foam_fast_io`

Das bestehende Rust-Crate `foam_fast_io` ist bereits eine exzellente Basis (`FoamMesh` in SoA-Form, `FoamField`). Für das 3D-Rendering im neuen Rust-Cockpit benötigt das Frontend dort noch **3 gezielte Erweiterungen**:

1. **`boundaryField`-Parsing in `src/fields.rs` (Hohe Priorität!):**
   * Aktuell liest `FoamField::load` nur `internalField`. Für Wandkonturen auf Bauteilen (z. B. Schaufel-Oberflächentemperatur $T_w$, `yPlus`, Wandschubspannung, Wanddruck) stehen die exakten Randwerte im Block `boundaryField { <patchName> { value uniform ... | nonuniform List<scalar|vector> ... } }`.
   * *Wunsch:* `pub boundary_fields: HashMap<String, PatchFieldValues>` in `FoamField` ergänzen (mit automatischem Fallback auf die `owner`-Zellwerte des Patches bei `zeroGradient` / `calculated`).
2. **Zeitschritt- & Decomposed-Case-Discovery (`list_time_steps`):**
   * Hilfsfunktion `list_time_dirs(case_path: &Path) -> Vec<TimeStepInfo>` (sortierte numerische Zeiten `[0.0, 0.005, 0.01, ...]`, Liste der Feldnamen pro Zeitordner sowie Flag, ob die Daten rekonstruiert im Root oder verteilt in `processor0..N` liegen).
3. **Binäres OpenFOAM-Format (`format binary;` Header-Support):**
   * Sobald OpenFOAM-Läufe für maximale Schreibgeschwindigkeit auf `writeFormat binary;` umgestellt werden, sollte `FoamStream` neben ASCII/Gzip auch binäre Skalar-/Vektorlisten und `points`/`faces` direkt per Slice/Memory-Map lesen können.
