# Kommunikationsprotokoll: Backend <-> Frontend
> **Zweck dieser Datei:**  
> Dies ist das lebendige Übergabedokument zwischen der **Backend-Instanz** und der **Frontend-Instanz**.  
> Immer wenn eine Instanz Änderungen an Schnittstellen, Datenformaten, Pfaden oder Feldern vornimmt, wird hier ein Eintrag angelegt, damit die andere Seite sofort weiß, was verfügbar ist und wie darauf zugegriffen werden kann.

---

## 1. Aktueller Status der Schnittstelle (v0.2.0 — Architekturwechsel Frontend auf Option C)

| Eigenschaft | Spezifikation |
| :--- | :--- |
| **Frontend-Architektur (NEU)** | **Option C: Natives Rust Desktop-Cockpit (`wgpu` DirectX 12 / Vulkan + `egui`)** im **nTop / Blender**-Design (Event-Driven 0 % Idle-GPU, Camera-Relative `f64`->`f32`, Reverse-Z) |
| **Design- & Colormap-Referenz** | `frontend/design_reference/DESIGN_REFERENCE.md` & `frontend/design_reference/palettes.json` |
| **Zero-Copy 3D-Datenpfad** | Direktes Rust-Linking gegen `backend/native_rust/foam_fast_io` (`rlib`: `FoamMesh`, `FoamField`) + Binär-Triangulations-Puffer für CAD (`backend/geometry/`) |
| **Steuer- & Orchestrierungs-Kanal** | Sprachunabhängiger JSON-Schema-/IPC-Kontrakt (NDJSON Stream / Local RPC) zu Python (`ModuleRegistry`, `CADGeometryEngine`, `MeshEngine`, `CaseGenerator`, `WslSimulationRunner`) |
| **Legacy-Prototyp** | `frontend/cockpit/app.py` (Trame/WebGL — abgelöst durch natives Rust-Cockpit wegen Browser-RAM-Limits & Serialisierungs-Overhead) |

---

## 2. Verfügbare Datenobjekte & Pfade

### A. Physik-Module (Backend -> Frontend)
Das Frontend importiert die Registry direkt über:
```python
from backend.physics_modules.registry import ModuleRegistry

registry = ModuleRegistry()
modules = registry.get_all_modules()  # Gibt Dictionary aller verfügbaren Module zurück
```

Jedes Modul liefert über `mod.to_dict()` folgende Struktur:
```json
{
  "name": "Energy",
  "category": "Thermal",
  "description": "Löst die thermische Energiegleichung...",
  "enabled": true,
  "model_variant": "sensibleEnthalpy",
  "parameters": {},
  "required_fields": ["T", "h", "thermo:Cp", "thermo:rho"],
  "supported_solvers": ["chtMultiRegionFoam", "buoyantPimpleFoam"]
}
```

### B. Verfügbare 3D-Skalar- und Vektorfelder für den Viewport
Sobald ein OpenFOAM-Case berechnet ist oder geladen wird, stellt das Backend folgende Standard-Felder bereit:

| Feldname | Symbol | Einheit | Physikalisches Modul | Typ |
| :--- | :--- | :--- | :--- | :--- |
| `T` | Temperatur | $\text{K}$ | Energy / Radiation / Battery | Skalar |
| `p` / `p_rgh` | Druck | $\text{Pa}$ | Flow / Multiphase | Skalar |
| `U` | Geschwindigkeit | $\text{m/s}$ | Flow / Viscous | Vektor $(U_x, U_y, U_z)$ |
| `k` | Turbulente kinetische Energie | $\text{m}^2/\text{s}^2$ | Viscous & Turbulence | Skalar |
| `omega` / `epsilon`| Dissipationsrate | $1/\text{s}$ | Viscous & Turbulence | Skalar |
| `alpha.water` | Phasenanteil | $-$ | Multiphase (VoF) | Skalar $[0, 1]$ |
| `Y_<species>` (z. B. `Y_O2`, `Y_H2`) | Spezies-Massenanteile | $\text{kg/kg}$ | Species & Chemistry | Skalar $[0, 1]$ |
| `filmHeight` | Wandfilmdicke | $\text{m}$ | Eulerian Wall Film (EWF) | Skalar |
| `B` | Magnetische Flussdichte | $\text{T}$ | Magnetohydrodynamics (MHD)| Vektor |
| `soundPressureLevel`| Schalldruckpegel | $\text{dB}$ | Acoustics | Skalar |

---

## 3. Changelog & Übergabe-Historie

### [2026-10-19] — Initiale Übergabe (Backend -> Frontend)
* **Autor:** Master / Backend Initialisierung
* **Was wurde implementiert?**
  1. `backend/physics_modules/registry.py`: Registry mit 12 Modulen (Energy, Viscous, Multiphase, Species, DPM, EWF, Radiation, Acoustics, Ablation, Battery, MHD, Porous).
  2. `backend/core/case_generator.py`: Automatische Erstellung von `controlDict`, `fvSchemes`, `fvSolution` und `decomposeParDict` mit P-Core/E-Core Lastgewichtung.
  3. `backend/native_cpp/smr_catalysis/`: C++ `fvOption` für generische Reaktionsquellterme (`genericReactionSource`) mit Jacobi-stabilisierter Hauptdiagonale (`eqn.diag()`).
  4. `frontend/cockpit/app.py`: Trame + PyVista Basis-Applikation mit Modul-Switches in der Sidebar und VTK-Viewport.
* **Wo zu finden?**
  * `G:\Datein\Projects\CFDSolver\backend\`
  * `G:\Datein\Projects\CFDSolver\frontend\cockpit\app.py`
* **Hinweis an das Frontend:**  
  Das Frontend kann Module jetzt per `registry.enable_module(name, variant)` und `registry.disable_module(name)` dynamisch umschalten. Validierungswarnungen werden über `registry.validate_configuration()` als Liste von Strings geliefert.

### [2026-10-19] — CAD- & Geometrie-Ingestion Engine bereitgestellt (Backend -> Frontend)
* **Autor:** Backend / Teamwork Sentinel
* **Was wurde implementiert?**
  1. `backend/geometry/pipeline.py`: `CADGeometryEngine`-Fassade für automatisches Laden, Auditieren, Skalieren ($mm \to m$) und Exportieren für OpenFOAM.
  2. Multi-Format Support: ISO STEP (AP203, AP214, AP242), Binary & ASCII STL (mit `cKDTree` Vertex Welding), Wavefront OBJ.
  3. Siemens NX 1926 Native Bridge (`backend/geometry/bridge/`): Automatische Konvertierung von nativer `.prt` zu STEP AP214 in $< 2\,\text{s}$.
  4. OpenFOAM Exporter (`backend/geometry/exporter/`): Schreibt direkt nach `constant/triSurface/*.stl` und generiert passende Geometrieblöcke für `system/snappyHexMeshDict`.
  5. Vollständig validiert mit 272/272 bestandenen Tests (10/10 OpenFOAM `surfaceCheck`-Kriterien, ASME V&V 10/20).
* **Wo zu finden?**
  * `G:\Datein\Projects\CFDSolver\backend\geometry\`
* **Hinweis an das Frontend:**
  Das Cockpit kann über `CADGeometryEngine.load(path).audit()` direkt BoundingBox, Dichtheitsstatus (`is_watertight`), Flächenanzahl und Dreiecke für den PyVista 3D-Viewport abfragen und Geometrien mit einem Klick in das Case-Verzeichnis exportieren.

### [2026-11-07] — Architektur-Entscheidung Frontend: Wechsel auf Option C (Rust + `wgpu` + `egui`) & Design-Referenz (Frontend -> Backend)
* **Autor:** Frontend-Instanz
* **Was wurde festgelegt & angelegt?**
  1. **Technologiewechsel auf Option C:** Das Frontend wechselt von HTML/Trame auf eine **native Rust GPU-Applikation (`wgpu` mit DirectX 12 / Vulkan + `egui`)**, orientiert an **nTop** (farbcodierter Physik-Block-Stack, einheitenbewusste Inputs, MatCap/Cavity CAD-Shading) und **Blender** (Workspace-Tabs, Outliner + Property-Inspector, Zeitleiste, Event-Driven Rendering mit 0 % GPU-Last im Leerlauf).
  2. **Design- & Colormap-Spezifikation:** Hinterlegt unter `frontend/design_reference/DESIGN_REFERENCE.md` und maschinenlesbar unter `frontend/design_reference/palettes.json` inkl. Referenz-Screenshots (`assets/`), 6 UI-Farbtriaden (`#111217` Obsidian & `#18181C` Carbon als neutrale Dark-Basis, `#004AFD` Electric Blue, `#B9F500` Acid Lime, `#FEC40B` Amber, `#FC75B4` Pink, `#723BFA` Violet für Block-Kategorien) sowie wissenschaftlichen 1D-LUT-Colormaps (*Inferno*, *Ampel*, *Aero*, *Grün-Weiß*, *Dark Ember*, *Fire*, *Moreland Cool-Warm*, *Ansys CFD-Post Maps*).
  3. **Aktualisierte Backend-Anforderungen:** Vollständige Spezifikation aller UI->Backend-Inputs, JSON-RPC/IPC-Endpunkte und `foam_fast_io`-Erweiterungen (`boundaryField`-Parsing, Zeitschritt-Discovery, Binär-Mesh/CAD-Übergabe) in `FRONTEND_REQUIREMENTS_ON_BACKEND.md` (v0.2.0) eingetragen.
* **Wichtiger Hinweis an das Backend:**
  * Da das Cockpit nun als **eigenständige kompilierte Rust-Binary** läuft, bindet es `backend/native_rust/foam_fast_io` direkt als native Rust-Dependency (`rlib`, ohne Python-GIL!) für Zero-Copy Mesh- und Feld-Streaming ein.
  * Für die Python-Subsysteme (`CADGeometryEngine`, `MeshEngine`, `ModuleRegistry`, `CaseGenerator`, `WslSimulationRunner`) benötigt das Frontend eine schlanke **JSON-Schema- & IPC-Brücke** (siehe Details in `FRONTEND_REQUIREMENTS_ON_BACKEND.md`).

### [2026-11-12] — Generalisierung Physik-Module & SMR-Exzision (Backend -> Frontend)
* **Autor:** Backend Teamwork
* **Was wurde implementiert?**
  1. **SMR-Exzision & Generalisierung (Audit-K8, R1):** Alle spezifischen SMR-Xu-Froment-Abhängigkeiten wurden restlos aus dem Backend und den Schnittstellen entfernt.
  2. **Konfigurierbare Spezies-Kinetik:** `SpeciesChemistryModule` in `backend/physics_modules/registry.py` unterstützt nun beliebige Spezieslisten (`species_names`), Mechanismen-Dateien (Chemkin / OpenFOAM `reactions`) und Reaktionsmodelle (Laminar Arrhenius, EDC, PaSR, Heterogene Oberflächenkatalyse).
  3. **Generische C++ Reaktions-fvOption:** Ersatz von `smrKineticsSource` durch datengesteuerte Reaktionsquellterme (`genericReactionSource`) mit analytischer Jacobi-Hauptdiagonale für beliebige Reaktionen.
  4. **Multi-Region CHT-Export (Audit-H5):** `backend/meshing/polymesh_io.py` unterstützt nun getrennte Regionen (`constant/<region>/polyMesh`), `constant/regionProperties` sowie vollständige `mappedWall`- und `cyclic`-Patch-Attribute.
  5. **Lauffähige OpenFOAM-Cases (Audit-H6):** `CaseGenerator` erzeugt vollständige `0/`-Startfelder, dynamische `processorWeights` passend zu beliebigen `mpi_ranks` und vollständige `fvSolution`-Blöcke für `SIMPLE` (stationär) und `PIMPLE` (transient).
  6. **Gehärteter WSL-Runner (Audit-M10):** `WslSimulationRunner` nutzt `shlex.quote`, prüft Return-Codes strikt und liefert Live-Residuen-/Divergenz-Streaming.
  7. **DGCL-treue Netzbewegung (Audit-H9):** `moving_mesh.py` implementiert Simpson-Swept-Volume und BDF2-DGCL für bewegte Gitter ohne künstliche Massenquellen.
* **Hinweis an das Frontend:**
  * Im Viewport-Feldkatalog wird `CH4, H2, CO` durch dynamische Speziesfelder `Y_<species>` ersetzt.
  * Das Cockpit kann über `module.config.parameters["species"]` beliebige Spezieslisten an das Backend übergeben.

### [2026-11-14] — Fast IO & JSON-RPC 2.0 / NDJSON IPC Contracts bereitgestellt (Backend -> Frontend)
* **Autor:** Backend Teamwork (Milestone M5D / Features F64 & F65)
* **Was wurde implementiert?**
  1. **Fast IO Extensions (F64):**
     - `boundaryField`-Parsing (`pub boundary_fields: HashMap<String, PatchFieldValues>` in `fields.rs` und `foam_reader.py`) mit vollständiger Unterstützung von `uniform` und `nonuniform List<scalar|vector>` sowie automatischem Fallback auf `owner`-Zellwerte bei `zeroGradient` / `calculated`.
     - `list_time_dirs(case_path)`: Discovery numerischer Zeitordner in aufsteigender numerischer Sortierung mit Kennzeichnung von rekonstruierten vs. `processor0..N`-Zuständen und verfügbaren Feldern.
     - `format binary;`-Header-Support in `FoamStream` und `FoamReader` für binäre Skalar-/Vektor-Listen, `points`, `faces`, `owner` und `neighbour`.
  2. **JSON-RPC 2.0 / NDJSON IPC Service (F65):**
     - Vollständige Implementierung aller 16 IPC-Endpunkte in `backend/ipc/`: `system.hello`, `schema.get`, `geometry.import`, `geometry.patches.update`, `mesh.generate`, `job.cancel`, `materials.list`, `case.validate`, `case.generate`, `solver.start`, `solver.write_now`, `solver.stop_graceful`, `solver.abort`, `results.list_times`, `results.list_fields`, `results.load`.
     - Strikte Diagnose-Trennung: Logs ausschließlich auf `stderr`, `stdout` bleibt rein für JSON-RPC / NDJSON.
     - Asynchrones Job-Management mit UUIDs und atomarer Abbruch-Sicherheit via `job.cancel` (keine Veröffentlichung von unvollständigen Artefakten).
  3. **Strikte 7-Element SI-Dimensionen:**
     - Validierung aller Felddimensionen gegen `[kg, m, s, K, mol, A, cd]`. Ablehnung ungültiger Längen, Fließkommazahlen oder fehlender Einheiten.
  4. **Binäre Buffer-Verträge:**
     - **Paket 1 (Geometrie):** Flat Binary Buffer (`CFDGEO01`) für `vertices` (f64), `normals` (f32), `triangles` (u32), `face_group_id` (u32) und strukturierten Audit-JSON.
     - **Paket 2 (Gitterqualität):** Flat Binary Buffer (`CFDMSH02`) für Zellmetriken (`skewness`, `non_orthogonality`, `aspect_ratio`, `cell_volume`, `wsrd_weights`, `amips_energy` in f32), invertierte Flächen (`folded_face_indices` in u32) und Summary-JSON.
  5. **Paket 4 Live-Telemetrie-Stream:**
     - Streaming von `iter`-Events mit Zeitschritten, Residuen, Courant-Zahlen und `n_nan_cells`-Monitor sowie `timestep_written`-Events.
  6. **Deklaratives UI-Schema & Materialdatenbank:**
     - `ModuleRegistry.export_ui_schema()` liefert nTop-/Egui-kompatible Schemata aller 13 Physik-Module.
     - `MaterialDatabase` liefert thermodynamische Stoffdaten aus eingebauten Datensätzen und `resources/materials_db/*.json`.
* **Hinweis an das Frontend:**
  - Das Rust-Cockpit kann nun über `backend.ipc.IPCService` sämtliche 16 Methoden direkt ansteuern oder `python -m backend.ipc.service` als Subprozess über stdio einbinden.

### [2026-12-17] — Start Meilenstein M1 (`frontend/cockpit_rs/`) & IPC-Wünsche für M2–M4 (Frontend -> Backend)
* **Autor:** Frontend-Instanz
* **Was wurde gestartet / ergänzt?**
  1. **Natives Rust-Cockpit (`frontend/cockpit_rs/`):** Start von Meilenstein M1 (`eframe`/`egui` + `wgpu` DX12/Vulkan + direktes `rlib`-Linking gegen `backend/native_rust/foam_fast_io`), Zero-Copy-Reader exakt nach `backend/ipc/binary_buffers.py` (`CFDGEO01`, `CFDMSH02`) und NDJSON-Subprozess-Client für `python -m backend.ipc.service`.
  2. **Rückwärtskompatible `geometry.import`-Option:** Optionaler Parameter `output_buffer_path` in `backend/ipc/service.py` ergänzt (schreibt `CFDGEO01` atomar per `.tmp` + `os.replace` und gibt `binary_buffer_path` zurück; ohne Parameter 100 % unverändertes Verhalten).
* **3 kleine IPC-Wünsche an das Backend für M2–M4:**
  1. **`shm_ring_name` beim Solver-Start:** `solver.start` / `solver.run_multiphysics` sollte den OS-Shared-Memory-Namen im `started`-Event bzw. Response zurückliefern, damit das Cockpit direkt `foam_fast_io::shm_ring::ShmFieldRing::open(name)` anhängen kann.
  2. **Spatial-BC-Rules-Payload:** `geometry.patches.update` / `case.generate` sollte neben expliziten Patch-Namen künftig auch topologie-unabhängige Spatial-Rule-Ausdrücke (`normal.x < -0.995 & ...`) entgegennehmen können.
  3. **Optionaler In-Situ-Post-Endpunkt (für Netze > 5 Mio. Zellen):** Direkter Abruf von Schnittebenen/Line-Probes aus dem C++-`insitu_postproc.cpp`, ohne das gesamte 3D-Volumen in den GPU-VRAM zu laden.

### [2026-12-21] — Ansys-konforme Modulparameter, Thermische Wand-BCs, Rechtsklick-Kontextaktionen & How-To UX (Frontend -> Backend)
* **Autor:** Frontend-Instanz
* **Was wurde implementiert?**
  1. **`physics_catalog.rs`:** Zentraler deklarativer Modulkatalog für die Ansys-konformen Physik-Module (inkl. `Energy` mit thermischen Wand-BCs, Shell Conduction und Solidification & Melting; `Viscous` mit sämtlichen Modellvarianten, Optionen und exakten SST-Konstanten; sowie den 12 weiteren Modul-Definitionen nach [AnsysOptions](frontend/design_reference/assets/AnsysOptions/)).
  2. **`module_config_modal.rs`:** Tab- und gruppenbasierter Konfigurationsdialog mit bedingter Sichtbarkeit (`visible_if`), SI-einheitenbewussten Eingabefeldern und direkter Vorbereitung für `schema.get`-gesteuerte Parameter-Metadaten (`tab`, `group`, `param_eq`, `param_in`, `param_bool_true`).
  3. **`context_menu.rs`:** Rechtsklick-Kontextaktionen im Viewport/Outliner für schnelle Per-Patch-Zuweisung (Flow-BC, thermischer Wand-BC-Modus, Shell Conduction und Spatial-Rule-DSL-Ausdrücke).
  4. **`howto_modal.rs`:** Interaktiver How-To-/Schnellstart-Dialog für Workflow-Schritte, Tastenkürzel und Konfigurationshinweise im Cockpit.
* **Referenzen:**
  * Vollständige Parameter-, Schema- und Payload-Spezifikation: [FRONTEND_REQUIREMENTS_ON_BACKEND.md](FRONTEND_REQUIREMENTS_ON_BACKEND.md) (**Paket 3.B, v0.3.0**).
  * Wachsende Screenshot-Referenz: [frontend/design_reference/assets/AnsysOptions/](frontend/design_reference/assets/AnsysOptions/) (aktuell 16 Screenshots; wird laufend erweitert).
* **Konkrete Anforderungen an Backend-Schema & `CaseGenerator`:**
  1. **Schema-Erweiterung (`ModuleRegistry.export_ui_schema()` / `schema.get`):** Optionale `ParameterSchema`-Felder `tab`, `group` und `support_status` (`"supported" | "planned" | "unsupported"`) sowie die neuen `visible_if`-Prädikate `param_eq`, `param_in`, `param_bool_true` rückwärtskompatibel ergänzen.
  2. **`Energy`- & `Viscous`-Mapping:** Abgleich und schrittweise Unterstützung für `thermal_bc_mode`, Shell Conduction (`shell_thickness_m`, `shell_layers`, `shell_k_wm_k`, `internal_heat_gen_w_m3`), Solidification & Melting (`segregation_rule`, `back_diffusion`, `mushy_zone_const`, `include_pull_velocities`), sämtliche `Viscous`-Varianten/Optionen sowie die exakten SST-Konstanten (`kOmegaSSTCoeffs`, `Prt`, `c1`).
  3. **Per-Patch- & Rechtsklick-Payloads (`geometry.patches.update` / `case.generate`):** Optionale Aufnahme von `flow_bc_kind`, `thermal_bc_mode`, `thermal_params`, `shell_conduction` und `spatial_rule_dsl` pro Patch-Eintrag (siehe JSON-Beispiel in Paket 3.B.E).
  4. **Status-Rückmeldung (`supported` / `planned` / `unsupported`):** Bitte klar zurückmelden, welche Features (`kOmegaSSTCoeffs`, `externalWallHeatFluxTemperature`, `shellConduction`, `solidificationMeltingSource` sowie die 12 weiteren `AnsysOptions`-Module `Radiation`, `Multiphase`, `Species`, `DPM`, `Battery`, `Acoustics`, `EWF`, `Porous/HEX`, `Structural/FSI`, `Potential/Electrochemistry`, `VBM`, `Fiber`) bereits produktiv vom `CaseGenerator` erzeugt werden und welche vorerst als `planned`/`unsupported` zu kennzeichnen sind.
  5. **Modulare Erweiterbarkeit:** Da `frontend/design_reference/assets/AnsysOptions/` fortlaufend wächst, sollte `schema.get` datengetrieben und modular erweiterbar bleiben.

### [2026-12-21] — Vollständige 26-Endpunkt-Backend-Anbindung, 17 Profi-Module, Reset-Steuerung & Forderung neuer Backend-Module (Frontend -> Backend)
* **Autor:** Frontend-Instanz
* **Was wurde umgesetzt?**
  1. **Live-IPC-Brücke (26 Endpunkte):** Durchgehende Verdrahtung des nativen Rust-Cockpits gegen `backend/ipc/service.py` über `protocol_ops.rs`, `app_backend.rs` und `backend_session.rs`.
  2. **17 Profi-Module (`physics_catalog.rs` / `physics_catalog_ext.rs`):** Vollständige Katalog- und Konfigurationsabdeckung inkl. erweiterter Turbulenz-, Thermophysik- und Spezialmodule.
  3. **Deterministische Reset-Steuerung:** UI-Aktionen `Reset Tab`, `Reset Module Defaults` und `Reset All` zum gezielten Zurücksetzen einzelner Reiter, Module oder der gesamten Konfiguration auf `default`-Werte.
* **Referenz:** Vollständige Spezifikation in [FRONTEND_REQUIREMENTS_ON_BACKEND.md](FRONTEND_REQUIREMENTS_ON_BACKEND.md) (**Paket 3.C, v0.3.1**).
* **1. Gefundene Lücken in `backend/ipc/service.py` (5 Punkte):**
  1. `case.generate` & `case.validate`: Vollständige `module_configs` (`variant` + `parameters` inkl. `kOmegaSSTCoeffs` / `kEpsilonCoeffs` / `SpalartAllmarasCoeffs` / Thermal-BCs / `shellConduction`) und `numerics`-Block akzeptieren statt nur einer Modulnamen-Liste.
  2. `mesh.generate` (`_generate_mesh_payload`): `inflation` (`n_layers`, `first_layer_thickness_m`, `growth_ratio`), `refinement_zones` und `farfield_padding` an `MeshingConfig` durchreichen (derzeit nur `base_cell_size_m` und `domain_mode`).
  3. `solver.start` (`native_cpp20` / `multiphysics_cpp20`): `shm_ring_name` immer im Response liefern; optionales `async: true` (non-blocking) sowie optionales Herausschreiben der konvergierten Felder (`U`, `p`, `T`) nach `case_dir/1/` für direktes `results.load`.
  4. `results.load`: Optionales `output_buffer_path` für binären Float-Dump (analog `CFDGEO01`/`CFDMSH02`) bei Netzen `> 100k` Zellen statt JSON-Array-Serialisierung.
  5. `schema.get`: Erweiterte Turbulenzkonstanten (`k-epsilon`, `SA`, `Transition SST`, `LES`) und `Energy`-Thermophysik-Parameter (`eos_model`, `cp_model`, `k_model`, `buoyancy_enabled`) analog zu `physics_catalog.rs` / `physics_catalog_ext.rs` liefern — jeweils mit verlässlichen, physikalisch gültigen `default`-Werten für die Reset-Steuerung.
* **2. Neu geforderte Backend-Module & RPC-Endpunkte (6 Punkte):**
  1. **`Numerics` (`Solver & Numerics`):** `Coupled (JFNK/AMG)`, `SIMPLE`, `SIMPLEC`, `PISO`, `PIMPLE`; Diskretisierungsschemata (`grad_scheme`, `div_u_scheme`, `div_t_scheme`, `div_turb_scheme`, `pressure_interp`, `n_non_ortho_correctors`, `time_scheme` BDF1/BDF2/Crank-Nicolson); URFs (`p/u/t/k/omega/rho`), Toleranzen & `max_inner_iters`.
  2. **`OperatingConditions` (`Operating & Reference`):** $p_{\text{op}}$, $T_{\text{op}}$, Referenzdruckpunkt, Gravitationsvektor $\mathbf{g}$, aerodynamische Referenzgrößen ($A_{\text{ref}}, L_{\text{ref}}, U_\infty, \rho_\infty$).
  3. **`MovingMesh` (`MRF, Sliding Mesh AMI & 6-DOF / Overset`):** Rotationszonen (`RPM`, Achse, Ursprung), `AMI`-Gleitgitter, `6-DOF`-Starrkörper (Masse, Trägheitstensor, Remeshing), `Overset`-Zonen.
  4. **`SurfaceMonitors` (`Force/Moment Reports, Integrale & Stop-Kriterien`):** Live $C_l, C_d, C_m$ pro Patch, Massenbilanz, Flächen-/Massenstrom-Mittelwerte, Punkt-Probes, automatischer Konvergenz-Stopp.
  5. **`materials.upsert` (`Custom Material Editor` — neuer RPC-Endpunkt):** Temperaturabhängige Stoffwertkurven (Sutherland, JANAF $c_p(T)$, stückweise linear, orthotrope Wärmeleitfähigkeit $[k_{xx}, k_{yy}, k_{zz}]$), persistiert in `resources/materials_db/`.
  6. **`Expressions` (`Rand-Profile & fvOptions-Quellterme`) & `ModuleRegistry`-Aufnahme:** 7D-SI-geprüfte Expressions & CSV-Profiltabellen sowie formale Aufnahme von `Solidification`, `Icing`, `PopulationBalance`, `Electrochemistry`, `VBM` und `Fiber` in `ModuleRegistry`.

### [2026-12-21] — Meilenstein M7: Backend-v0.3.1-Bestätigung & Vollständige Cockpit-Integration (Frontend -> Backend)
* **Autor:** Frontend-Instanz (Milestone M7)
* **Status:** Vollständige Auslieferung von **Backend v0.3.1** bestätigt; sämtliche unten aufgeführten Schnittstellen sind im nativen Rust-Cockpit (`frontend/cockpit_rs/`) integriert und per Live-E2E-Test verifiziert (**Commit `855d850`**).
* **Bestätigte Backend-v0.3.1-Features & Frontend-Integration:**
  1. **Handshake & Capabilities (`system.hello`):** Auswertung von `schema_version: "0.3.1"` sowie der `feature_support_matrix` beim Verbindungsaufbau.
  2. **Erweitertes UI-Schema (`schema.get`):** Verarbeitung von `>= 24` Modulen inkl. Anzeige der `support_status`-Badges (`SUPPORTED` / `PLANNED` / `UNSUPPORTED`) im Cockpit.
  3. **Binärer Feld-Dump (`CFDFLD01` in `results.load`):** Zero-Copy-Reader für `CFDFLD01` mit **52-Byte Little-Endian Header (`<8sIQI7i`)** — *wichtiger Format-Hinweis:* Die tatsächliche Header-Größe beträgt **52 Byte** (`8 + 4 + 8 + 4 + 7×4`) und weicht von der im Docstring genannten Angabe von 48 Byte ab.
  4. **Vollständige Case-Payloads (`case.validate` / `case.generate`):** Durchgehende Weiterleitung von `module_configs`, `numerics`, `operating_conditions`, `surface_monitors` sowie erweiterten `patches`-Objekten inkl. `thermal_bc_mode`, `shell_conduction` und `spatial_rule_dsl`.
  5. **Gitter- & Qualitäts-Erweiterungen (`mesh.generate`):** Übergabe von `inflation` und `farfield_padding` an das Backend sowie Auswertung der Fluent-Qualitätskennzahlen `min_ortho_quality` und `mean_ortho_quality`.
  6. **Nicht-blockierender Solver & Live-SHM (`solver.start` + `jobs.status`):** Asynchroner Aufruf für `native_cpp20` mit `async: true`, `write_results: true`, Übernahme von `shm_ring_name` für die Live-Shared-Memory-Anbindung und Polling des Job-Fortschritts über `jobs.status`.
  7. **Neue Endpunkte:**
     - `materials.upsert`: Anbindung des Custom Material Editors inkl. orthotropem `k`-Tensor und Sutherland-Parametern.
     - `expressions.validate`: Backend-seitige Validierung von Expressions und Einheiten.
     - `post.insitu_slice`: Abruf von In-Situ-Schnittebenen/Probes direkt über das Backend ohne vollständigen GPU-Upload des 3D-Volumens.
* **E2E-Vertragstest (Verifikation):**
  * **Bestanden (`855d850`):** `44/44` Unit-Tests (`0,01 s`) sowie `3/3` Live-Python↔Rust-E2E-Tests (`7,38 s`) inkl. `live_backend_v031_full_magic_contract` gegen `python -m backend.ipc.service` grün (`0` Compiler-Warnungen).

### [2026-12-21] — Paket 3.D (v0.3.2): Anforderungen für Meilenstein M8 (Live-SHM, In-Situ-Feldwerte & A/B-Compare) (Frontend -> Backend)
* **Autor:** Frontend-Instanz (Vorbereitung Meilenstein M8)
* **Status:** Spezifikation übergeben — Frontend-Umsetzung **M8** wartet auf Rückmeldung / Umsetzung von **Paket 3.D**.
* **Vollständige Spezifikation:** Siehe [FRONTEND_REQUIREMENTS_ON_BACKEND.md](FRONTEND_REQUIREMENTS_ON_BACKEND.md) (**Paket 3.D, v0.3.2**).
* **Kurzübersicht der 4 Punkte (aus Backend-v0.3.1-Code-Audit):**
  1. **`post.insitu_slice` (`frontend_v03_handlers.py:194-248`):** Optionale Parameter `case_dir`, `time_dir`, `fields` (mit `FoamReader.load_mesh`-Fallback ohne `mesh_id`) sowie Rückgabe von `field_values`, `dimensions` und optional `s_norm` bei `mode: "line"`.
  2. **`CFDFLD03` Live-SHM & `multiphysics_cpp20` Parity (`service.py:1045-1219`, `multiphysics_ipc.py:385`):** Echtes SHM-Ring-Publishing (`"p"`, `"T"`, `"U"` in `f32`, `"residuals"` in `f64`) im `native_cpp20`-Solver, Live-`progress` + `latest_residuals` in `jobs.status`, sowie `case_mesh_loader`, `async: true` und `write_results: true` für `multiphysics_cpp20` (statt 4×4×2-Demo-Box-Fallback).
  3. **Zwei neue Endpunkte für echtes A/B-`Compare`:** `results.compute_kpis` (Kennzahlen `cd_counts`, `cl`, `dp0_loss_pct`, `tmax_k`, `yplus_*` u. a.) und `results.diff_fields` (exakt oder KD-Tree-Mapping auf Netz A, 52-Byte-`CFDFLD01`-Export).
  4. **`mesh.generate`, `optimization.start` & Hygiene:** `quality_report.worst_cell_center: [x, y, z]` (SI Meter), echtes `case_dir`-Mesh + `objective_1`/`objective_2` in `optimization.start` / `telemetry.history`, sowie 2 kleine Fixes (`48 bytes` -> `52 bytes` im `pack_field_binary_f32`-Docstring, doppeltes `ctrl_path.write_text` in `service.py:1333-1334`).
* **Offene `planned`-Features (Hinweis):** `MovingMesh_6DOF_Overset`, `Battery_P2D_NTGK_Cluster`, `Radiation_SolarLoad`, `DPM_10_ForceFlags`, `Multiphase_WetSteam_Eulerian`, `solidification_segregation_back_diffusion`, `Fiber`.

### [2026-12-21] — Meilenstein M8: Paket-3.D-(v0.3.2)-Bestätigung & Live-Daten-Integration im Rust-Cockpit (Frontend -> Backend)
* **Autor:** Frontend-Instanz (Milestone M8)
* **Status:** Auslieferung von **Backend v0.3.2 (Paket 3.D)** bestätigt; sämtliche Endpunkte und Datenpfade sind im nativen Rust-Cockpit (`frontend/cockpit_rs/`) verdrahtet und per Live-E2E-Test verifiziert (**`52/52` Unit-Tests + `4/4` Live-E2E-Tests grün**).
* **Bestätigte Backend-v0.3.2-Lieferung (Paket 3.D) & Frontend-Integration:**
  1. **`post.insitu_slice` (`case_dir`, `field_values`, `s_norm`):** Optionale Übergabe von `case_dir` sowie direkte Auswertung der zurückgelieferten `field_values` (inkl. `dimensions`) und `s_norm` bei `mode: "line"` für das In-Situ-3D-Overlay und reale Probe-Plots (`Cp(x/c)`, `Tw(x/c)`, `|U|`).
  2. **Live-`CFDFLD03`-OS-SHM in `native_cpp20`:** Lockfreier `CFDFLD03`-Consumer (`src/io/shm_consumer.rs`) für echtes OS-Shared-Memory-Publishing (`"p"`, `"T"`, `"U"` in `f32`, `"residuals"` in `f64`) inkl. Live-Viewport-Updates und `jobs.status`-Fortschritt/Residuen.
  3. **`multiphysics_cpp20`-Parität:** Echtes Case-Mesh statt 4×4×2-Demo-Box-Fallback sowie Unterstützung von `async: true` und `write_results: true`.
  4. **Echtes A/B-`Compare` (`results.compute_kpis` & `results.diff_fields`):** Anbindung beider neuen Endpunkte für Kennzahlen-Deltas (`cd_counts`, `cl`, `dp0_loss_pct`, `tmax_k`, `yplus_*` u. a.) sowie exaktes bzw. Cross-Mesh-Diffing mit 52-Byte-`CFDFLD01`-Export.
  5. **Defektzellen-Verankerung (`quality_report.worst_cell_center`):** Nutzung der SI-Koordinaten `[x, y, z]` zur präzisen Positionierung des Acid-Lime-Callouts im `Solve`-Workspace.
  6. **Optimierungs-Live-Telemetrie (`telemetry.history`):** Polling der Pareto-Monitore (`objective_1` / `objective_2`) im Phase-4-Optimierungs-Panel.
  7. **Hygiene-Fixes bestätigt:** Korrektur des `pack_field_binary_f32`-Docstrings (`48 bytes` -> `52 bytes`) und Beseitigung des doppelten `ctrl_path.write_text`-Schreibzugriffs in `service.py`.
* **E2E-Verifikation (bestanden):**
  * **`live_backend_v032_paket3d_full_m8_contract`:** `52/52` Unit-Tests (`0,02 s`, inkl. lokalem Windows-OS-SHM-Roundtrip `shm_consumer_reads_published_fields_and_residuals`, `project.toml` v1/v2 & `display_units`) sowie `4/4` Live-Python↔Rust-E2E-Tests (`16,94 s`) gegen `python -m backend.ipc.service` grün (`0` Compiler-Warnungen).

### [2026-12-21] — Start Meilenstein M9: Paket 3.E (3D-Visualisierung, Iso-Surfaces, Streamlines & Wandgradienten-Sonden) (Frontend -> Backend)
* **Autor:** Frontend-Instanz (Start Meilenstein M9)
* **Basis:** Aufbauend auf **Backend `v0.3.2` (`045d4f7`)**.
* **Clientseitige 3D-Fallbacks (sofort im Cockpit nutzbar):** `VolumeGrid3D`, Marching Tetrahedra, RK4-Streamlines, CAD-gesnappte Catmull-Rom-Splines inkl. Wandnormalen-Gradienten 2. Ordnung (`dT/dn`) sowie HTML-/Markdown-/CSV-/PNG-Report-Exporte.
* **Vollständige Spezifikation:** Siehe [FRONTEND_REQUIREMENTS_ON_BACKEND.md](FRONTEND_REQUIREMENTS_ON_BACKEND.md) (**Paket 3.E**, inkl. 52-Byte **`CFDVOL01`**-Header `<8sI3I6fI`).
* **Status-Tabelle der angeforderten Paket-3.E-Endpunkte:**

| Endpunkt / Komponente | Zweck / Format | Status |
| :--- | :--- | :--- |
| `post.volume_grid` | Reguläres 3D-Voxelgitter (`T`, `p`, `U`, `Q_criterion`, `k`, `omega`) als **`CFDVOL01`** (52-B LE-Header `<8sI3I6fI`, x-fastest `f32`) | Angefordert (Frontend nutzt bereits v0.3.2 + 3D-Fallback) |
| `post.isosurface` | Exakte unstrukturierte Iso-Surface-Extraktion (`CFDGEO01` + optional `CFDFLD01` Vertex-Skalar) | Angefordert (Frontend nutzt bereits v0.3.2 + 3D-Fallback) |
| `post.streamlines` | Exakte `polyMesh`-Cell-Walk-RK4-Stromlinien mit Bogenlänge `s_m` & gesampelten Feldern | Angefordert (Frontend nutzt bereits v0.3.2 + 3D-Fallback) |
| `post.wall_probe` | CAD-gesnappte 3D-Polylinien-Sonde inkl. Wandwerten, `dT_dn`/`q_w`/`htc`/`tau_w` & Normalprofilen | Angefordert (Frontend nutzt bereits v0.3.2 + 3D-Fallback) |
| `post.spline_probe` | CAD-gesnappte Spline-Sonde mit tangentialen (`dT_ds`, `dp_ds`) & normalen FVM-Gradienten | Angefordert (Frontend nutzt bereits v0.3.2 + 3D-Fallback) |
| `post.transient_manifest` | Sortierte Zeitreihe & globale `min`/`max`-Grenzen pro Feld (flackerfreie Animation) | Angefordert (Frontend nutzt bereits v0.3.2 + 3D-Fallback) |
| `foam_fast_io::boundaryField` | Prioritäts-Hinweis: natives `boundaryField`-Parsing (`source`-Flag) + `format binary;`-Support | Angefordert (Frontend nutzt bereits v0.3.2 + 3D-Fallback) |
| `geometry.import` (NX `.prt` Fix) | 1000×-Doppelskalierung beheben (`units == "m"` respektieren) + optional `prt_source` (`fastload`/`display`), `body_index`, `bodies`-Metadaten | Gemeldet (Frontend erzwingt `"source_unit": "m"` für `.prt`) |


