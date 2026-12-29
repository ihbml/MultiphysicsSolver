# Suggestions & Ideenpool: Frontend & 3D-Cockpit (Option C)
> **Architektur-Fokus:** Natives Rust Desktop-Cockpit (`wgpu` DirectX 12 / Vulkan + `egui`, optional `OpenXR`), Design-Orientierung an **nTop** & **Blender**.  
> **Design- & Farb-Referenz:** Siehe `frontend/design_reference/DESIGN_REFERENCE.md` und `frontend/design_reference/palettes.json`.

---

## 1. 3D-Visualisierung & `wgpu` GPU-Pipeline
* **Zwei-Phasen-Shading (CAD MatCap vs. Scientific Unlit):**
  * **CAD- & Vernetzungs-Modus:** Plastisches *MatCap-Shading* kombiniert mit *Screen-Space Cavity / Eye-Dome Lighting (EDL)* (wie in nTop & Blender) für maximale Tiefen- und Kantenlesbarkeit ohne manuelles Licht-Setup.
  * **CFD-Feld-Modus:** Streng unverfälschtes *Unlit Scientific Rendering* ohne Tone-Mapping (exakte Übereinstimmung mit der Legende) über vorberechnete 1D-LUT-Texturen im Oklab/CIELAB-Raum (stufenlos oder mit Ansys-artigen Iso-Bändern umschaltbar).
* **GPU Compute Slicing & Iso-Flächen:**
  * Echtzeit-Schnittebenen (X, Y, Z sowie frei drehbares 3D-Plane-Gizmo) direkt als WGSL-Compute-Shader über `FoamMesh` (`backend/native_rust/foam_fast_io`).
* **3D-Partikel-, Stromlinien- & LIC-Darstellung:**
  * GPU-instanzierte Strömungspartikel und Bänder entlang des Geschwindigkeitsvektors $\mathbf{U}$ sowie *Surface LIC* (Line Integral Convolution) für Wandschubspannungslinien und Ablösegebiete auf Schaufeloberflächen.
* **AR / XR-Ausbaustufe (`OpenXR`):**
  * Optionale Anbindung eines `OpenXR`-Render-Targets an denselben `wgpu`/Vulkan-Graphen zur maßstabsgetreuen 1:1-Inspektion von CAD-Baugruppen, Kühlkanälen und 3D-Wirbelstrukturen.

---

## 2. nTop- & Blender-orientierte UI/UX
* **Workspace-Tabs in der Top-Bar (Blender-Stil):**
  * Schneller Layout-Wechsel: `1. CAD & Domain` | `2. Meshing` | `3. Physics Setup` | `4. Solve & Monitors` | `5. Post-Processing`.
* **Farbcodierter Notebook-/Block-Stack (nTop-Stil, linkes Panel):**
  * Jedes Modul (Geometrie, Verfeinerung, Grenzschicht, Turbulenz, Katalyse, Strahlung, etc.) ist ein aufklappbarer Block mit semantischem Farbstreifen aus unseren definierten UI-Triaden (`#004AFD` Electric Blue, `#B9F500` Acid Lime, `#FEC40B` Amber, `#FC75B4` Pink, `#723BFA` Violet).
* **Outliner + Property-Inspector (rechtes Split-Panel):**
  * Oben: Hierarchischer Baum aller CAD-Körper, Zellzonen (`cellZones`) und Rand-Patches (`boundaries`) mit Sichtbarkeits-Auge und Drahtgitter-Toggle.
  * Unten: Kontextsensitive Detailparameter und schnelle Einheiten-Umschaltung (`K` $\leftrightarrow$ `°C`, `Pa` $\leftrightarrow$ `bar`, `m` $\leftrightarrow$ `mm`).
* **Multi-View Splitscreen & Live-Diagnose:**
  * Koppelbare Quadranten für 3D-Ansicht, logarithmische Echtzeit-Residuenkurven (`egui_plot`), 1D-Profildiagramme (z. B. $c_p$ oder $T_w$ über $x/c$) und automatischen `NaN`/Defektzellen-Detektor (`#B9F500` Acid Lime).

---

## 3. Selektiv adaptierte Konzepte aus `Qwen38maxCADRender1/2` (Ohne 1:1-Übernahme!)
* **6-Pass `wgpu` CAD- & Diagnose-Pipeline (aus `Qwen38maxCADRender1`, bereinigt um Qwen-Tessellierungsfehler):**
  * **Pass 1 (`cad_bg`):** Ruhiger vertikaler Studio-Gradient passend zur gewählten UI-Triade.
  * **Pass 2 (`cad_grid`):** Endloses Reverse-Z-Konstruktionsgitter per Fullscreen-Ray-Plane-Intersection (`fwidth()`-gefiltert, Horizont-Fade).
  * **Pass 3 (`cad_surface`):** Umschaltbar zwischen *MatCap/Curvature*, *Studio PBR*, *Gooch (Technical Illustration)*, *Zebra-Continuity* (Krümmungsanalyse) und unserem *Unlit Scientific CFD-LUT-Modus* (ohne ACES-Tonemapping!).
  * **Pass 4 (`cad_edges`):** Reverse-Z-gebiasetes Kanten-Overlay, das scharfe B-Rep-/Crease-Kanten von **offenen/nicht-wasserdichten Randkanten (`Boundary`)** unterscheidet und Lecks sofort farblich als *CAD-Doctor-Warnung* markiert.
  * **Pass 5 (`cad_pick`):** `R32Uint`-Offscreen-ID-Buffer für exaktes 1-Pixel-Patch- und Bauteil-Picking per Mausklick.
  * **Pass 6 (`cad_overlay`):** 3D-PMI-Bemaßungs-Callouts (Durchmesser `Ø`, Abstände, Flächenwinkel mit Knick-Führungslinien wie in `Qwen38maxCADRender2`) und geschlossene Schnittebenen-Kappen (*Capped Section Cuts* mit Schraffur statt hohler Schnitte).
* **Zweistufige Erweiterbarkeit (`bevy_ecs` + `Rhai`-Live-Scripting):**
  * **Kompilierte Rust-ECS-Plugins (`CadAddon`):** Fügen eigene Komponenten, Systeme (`PreUpdate`, `Update`, `PostUpdate`, `PreRender`) und `egui`-Panels hinzu, ohne den Core-Renderer anzufassen (*„Addons never touch the renderer“*).
  * **Laufzeit-Skripte (`Rhai`):** Erlauben dem Nutzer im laufenden Betrieb kleine parametrische Helfer (z. B. Lochkreis-Generator, Spaltmaß-/Clearance-Checker, automatisierte Randbedingungs-Zuweisung) inklusive eigener Mini-UI-Slider zu skripten.

---

## 4. Synthese der neuen Frontend-, Post-Processing- & WGSL-Shader-Spickzettel (Stand: 2026-11-18)

> **Kontext:** Auswertung der am 2026-11-15 ergänzten Spickzettel in [`resources/reference_spickzettel/LMArena/Frontend/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend) (vollständiger Index in **[`INDEX.md` Kategorie 7c & Snippets 18–20](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/INDEX.md)**).

| Spickzettel | Bewertung | Was wir konkret für das Rust-Cockpit (`wgpu` + `egui`) übernehmen |
| :--- | :---: | :--- |
| **[`ChatGPT6LunaMaxCAENoSync`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/ChatGPT6LunaMaxCAENoSync)**<br>*(ChatGPT 6 Luna Max: „FLUX / CFD“)* | ⭐⭐⭐⭐⭐ **(5.0 / 5)** | • **Zero-Copy `bytemuck`-Parser ([`buffers.rs`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/ChatGPT6LunaMaxCAENoSync/reference/rust/src/buffers.rs)):** Overflow-sichere (`checked_mul`/`checked_add`) Slice-Views für `CFDGEO01`, `CFDMSH02` und `CFDFLD03` ohne Kopieren.<br/>• **Camera-Relative `f64 -> (f32_hi, f32_lo)` Split + Reverse-Z ([`viewport.rs`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/ChatGPT6LunaMaxCAENoSync/reference/rust/src/viewport.rs)):** Verhindert Z-Fighting auf $\Delta y_1 = 10^{-6}\,\text{m}$ Grenzschichten (`Depth32Float`, `CompareFunction::GreaterEqual`, Clear `0.0`) + asynchrones 1×1 Pixel `R32Uint` GPU-Picking (`read_id_pixel`, 256-B Row-Alignment).<br/>• **Flat-Faceted Mesh Quality & WGSL-Shader ([`mesh_quality.rs`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/ChatGPT6LunaMaxCAENoSync/reference/rust/src/mesh_quality.rs), [`mesh_inspect.wgsl`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/ChatGPT6LunaMaxCAENoSync/reference/shaders/mesh_inspect.wgsl), [`surface_lic.wgsl`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/ChatGPT6LunaMaxCAENoSync/reference/shaders/surface_lic.wgsl), [`streamline.wgsl`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/ChatGPT6LunaMaxCAENoSync/reference/shaders/streamline.wgsl)):** `@interpolate(flat)` verhindert jedes Weichzeichnen von `NaN`-/Defektzellen; `@compute @workgroup_size(8,8,1)` berechnet 2D Surface-LIC für Wandschubspannungen $\boldsymbol{\tau}_w$; `vs_ribbon` zeichnet kamerazugewandte Geschwindigkeitsbänder.<br/>• **Lockfreie `RevisionClock` & Domänen-Typen ([`ipc.rs`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/ChatGPT6LunaMaxCAENoSync/reference/rust/src/ipc.rs), [`physics.rs`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/ChatGPT6LunaMaxCAENoSync/reference/rust/src/physics.rs)):** Invalidiert Patch-Zuweisungen automatisch bei neuem `mesh_revision` und trennt typsicher `AbsoluteP` vs. `ReducedPRgh` sowie `FirstLayerHeight` vs. `TargetYPlus`. |
| **[`Qwen27bCockpitCAENoSync`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/Qwen27bCockpitCAENoSync)**<br>*(Qwen 27B: „HydroCore“)* | ⭐⭐⭐⭐½ **(4.6 / 5)** | • **Perzeptueller $256\times 1$ Oklab-LUT-Generator ([`colormaps.ts`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/Qwen27bCockpitCAENoSync/src/fields/colormaps.ts)):** Interpoliert Stützstellen für `viridis`, `moreland`, `fire`, `darkEmber` und `traffic` in Ottossons Oklab-Raum $(L,a,b)$ inkl. optionaler Ansys-Band-Quantisierung und Isolinien-Abdunklung (`fract(t * bands) < 0.035`).<br/>• **2-Phasen MRT-Compositor & 3D Slice-Plane-Gizmo ([`shaders.wgsl`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/Qwen27bCockpitCAENoSync/rust/src/render/shaders.wgsl), [`engine.ts`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/Qwen27bCockpitCAENoSync/src/gl/engine.ts)):** Rendert `[albedo, normal, id]` in Phase 1 und verknüpft in Phase 2 MatCap + 4-Tap Normal-Luminanz-EDL (bzw. Unlit Field) mit Hover-/Selektions-Rändern sowie einem direkt im 3D-Raum ziehbaren Schnittebenen-Gizmo.<br/>• **4-Quadranten Quality-Splitscreen & Unicode-SI-Parser ([`parser.ts`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/Qwen27bCockpitCAENoSync/src/units/parser.ts)):** Formatiert den 7-Elemente-SI-Vektor als lesbare Hochzahlen (`kg·m⁻¹·s⁻²`) bei Einheitenfehlern (*Hinweis: die 2 kleinen Tippfehler in `rust/src/render/pipeline.rs:23,222` werden durch die korrekten Funktionen aus `ChatGPT6LunaMaxCAENoSync/viewport.rs` ersetzt*). |
| **[`CAEVisualisation1Unknown.txt`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/CAEVisualisation1Unknown.txt)**, **[`CAEVisualisation2Unknown.txt`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/CAEVisualisation2Unknown.txt)** & **[`MuseEmberMax`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/MuseEmberMax)** | ⭐⭐⭐⭐⭐ **(4.9 / 5)** / ⭐⭐⭐⭐☆ | • **Lock-Free SPMC Shared-Memory Consumer ([`CAEVisualisation2Unknown.txt#L537-L667`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/CAEVisualisation2Unknown.txt#L537-L667)):** Liest `Paket 3 (CFDFLD03)` im Rust-Cockpit per Seqlock + Refcount-Lease direkt aus dem OS-Shared-Memory (`CreateFileMappingA` / `shm_open`) mit 60–120 FPS ohne Kopie und ohne den Solver zu bremsen.<br/>• **64-Byte `CFDFLD03` Hex- & SPMC-Slot-Diagnose-Ansicht ([`MuseEmberMax/src/App.tsx`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/MuseEmberMax/src/App.tsx)):** Kompaktes Diagnose-Widget für das Cockpit-Footer-Dock zur Überwachung von Ringbuffer-Slot-Sequenzen, CRC32C-Prüfsummen und Consumer-Lag. |

---

## 5. Stage-2 Authoring-, Post-Processing- & IPC-Spickzettel (Stand: 2026-12-17)

> **Kontext:** Auswertung der am 23.11.2026 ergänzten Stage-2-Frontend-Spickzettel in [`resources/reference_spickzettel/LMArena/Frontend/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend) sowie der Rust-IPC-/Daemon-Bausteine vom 26.11.2026 in [`resources/reference_spickzettel/LMArena/Architecture/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Architecture).

| Spickzettel | Bewertung | Was wir konkret für Stage 2 & die IPC-Brücke übernehmen |
| :--- | :---: | :--- |
| **[`CAEVisOpus55Max.txt`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/CAEVisOpus55Max.txt)**<br>*(Claude Opus 5.5 Max: `rust/cfd_cockpit_stage2` ab Z. 4491)* | ⭐⭐⭐⭐⭐ **(4.9 / 5)** | • **Click-to-Author Spatial Boundary Rules (`rules/dsl.rs`, `synth.rs`, `pick.wgsl`):** Asynchrones `R32Uint`-Picking erzeugt topologie-unabhängige räumliche Regeln (`normal.x < -0.995 and abs(x - bbox.x_min) < 1e-4`, `cyl_radius_yz(...)`, `step_tag ~ "..."`) statt fragiler Face-IDs; `FaceStyle`-SSBO hebt Treffer in Electric Blue (`#004AFD`) und Regel-Überlappungen sofort in Warnrot (`#EF233C`) hervor.<br/>• **3D-Domain- & Physik-Actor-Gizmos (`gizmo/domain.rs`, `actors.rs`):** Farfield-Box in Vielfachen von $L$ (1/4-$L$-Snap + Blockage-Ratio), zylindrische MRF-Zone mit Live-Validierung ($U_{\text{tip}}, M_{\text{tip}}, \text{BPF}$), DPM-Spray-Injektor (Kegel + Rosin-Rammler $d_{32}$), FWH-Mikrofone (Abstandssphäre + Gutin-OASPL) und anisotrope poröse Medien mit drehbaren Hauptachsen $(e_1, e_2, e_3)$.<br/>• **GPU A/B-Differenz-Shader (`diff_field.wgsl` + `reduce_delta`):** Berechnet $\Delta\phi = \phi_B - \phi_A$ pro Fragment mit exakt bei $0$ zentrierter Moreland-LUT, Solid-Schraffur und Compute-Reduktion.<br/>*(Hinweis: Der Rust-Teil bricht bei Zeile 5377 ab; die fehlenden Module liefert `CAEVis1DSv41FlashHigh`.)* |
| **[`CAEVis1DSv41FlashHigh`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/CAEVis1DSv41FlashHigh/README.md)**<br>*(„AEROFORGE“ — vollständiges Rust-Crate [`rust-reference/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/CAEVis1DSv41FlashHigh/rust-reference/Cargo.toml))* | ⭐⭐⭐⭐⭐ **(4.9 / 5)** | • **7-Exponenten SI-AST-Parser & Typprüfer ([`si_units.rs`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/CAEVis1DSv41FlashHigh/rust-reference/src/si_units.rs)):** Prüft abgeleitete Feldausdrücke vor der Ausführung gegen `[kg, m, s, K, mol, A, cd]` und lehnt fehlerhafte Ausdrücke wie `p + 0.5 * dot(U, U)` mit konkretem Korrekturhinweis (*„multiply by Density rho“*) ab.<br/>• **3D Line-Probes & Engineering-Plots ([`probe.rs`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/CAEVis1DSv41FlashHigh/rust-reference/src/probe.rs)):** Trilineare Volumen- und baryzentrische Wand-Abtastung für Line-Rakes & Chord-Slices, direkt gekoppelt an `egui_plot` ($c_p(x/c)$, $T_w(x/c)$, $y^+(x/c)$ mit $y^+=1/30$-Bändern, $u^+(y^+)$ gegen Wandgesetz).<br/>• **A/B-Vergleich & Pareto-Front ([`compare.rs`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/CAEVis1DSv41FlashHigh/rust-reference/src/compare.rs)):** Synchronisierte Modi (`Wipe` / `Split` / `Delta`), `DELTA_WGSL`, KPI-Deltas (Drag Counts $\Delta C_d \cdot 10^4$, $\Delta p_0$-Verlust, $\Delta T_{\max}$) und Pareto-Front-Filter.<br/>• **Vollständiger Rule-Synthesizer ([`spatial_rule.rs`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/CAEVis1DSv41FlashHigh/rust-reference/src/spatial_rule.rs)):** `SmartSpatialRuleSynth` inkl. Overlap-Audit. |
| **[`CAEMimoV26Flash.txt`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/CAEMimoV26Flash.txt)** & **[`CAEVis2Seed21ProPrev`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/CAEVis2Seed21ProPrev/src/smart-rules.ts)** | ⭐⭐⭐½ **(3.6 / 5)** | Reine TypeScript/WebGL2-UI-Studien für dieselben 5 Stage-2-Features — ausschließlich als UI-/Panel-Layout-Inspiration nutzbar; der native Rust-Code wird aus `CAEVisOpus55Max` + `CAEVis1DSv41FlashHigh` adaptiert. |
| **[`HardwareAutoTuner1TCHy4`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Architecture/HardwareAutoTuner1TCHy4/native)** & **[`HardwareAutoTuner1Haiku55low`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Architecture/HardwareAutoTuner1Haiku55low/native)** *(26.11.2026)* | ⭐⭐⭐⭐☆ **(4.4 / 5)** | Fertige Rust-Bausteine für NDJSON-Multiplexing, Daemon-Lifecycle und exponentielles Backoff (`ndjson.rs`, `mux.rs`, `backoff.rs`) für eine absturzsichere Subprozess-Anbindung an `python -m backend.ipc.service`. |

> **Verbindlicher Vertrags-Warnhinweis (Single Source of Truth):** Die Binär-Header-Structs in den LMArena-Referenzen (z. B. `CAEVis1DSv41FlashHigh/rust-reference/src/solver_data.rs`) weichen im Byte-Layout von unserem realen Backend ab. Für das Cockpit gelten ausschließlich:
> 1. [`backend/ipc/binary_buffers.py`](file:///G:/Datein/Projects/CFDSolver/backend/ipc/binary_buffers.py) für `CFDGEO01` (Geometrie) und `CFDMSH02` (Gitterqualität),
> 2. [`backend/native_rust/foam_fast_io/src/shm_os.rs`](file:///G:/Datein/Projects/CFDSolver/backend/native_rust/foam_fast_io/src/shm_os.rs) & [`shm_ring.rs`](file:///G:/Datein/Projects/CFDSolver/backend/native_rust/foam_fast_io/src/shm_ring.rs) für `CFDFLD03` (Shared-Memory-Ring),
> 3. direktes Rust-Linking gegen [`foam_fast_io`](file:///G:/Datein/Projects/CFDSolver/backend/native_rust/foam_fast_io/Cargo.toml) (`rlib`).

---

## 6. Frontend-Roadmap & Implementierungsplan (`M0 → M4` für `frontend/cockpit_rs/`)

> **Ziel:** Aufbau eines produktionsreifen, nativen Rust Desktop-Cockpits (`wgpu` DX12/Vulkan + `egui` + `egui_plot` + `rhai`) in vier vertikal testbaren Meilensteinen — direkt angebunden an die bereits fertigen 16 Backend-IPC-Endpunkte ([`service.py`](file:///G:/Datein/Projects/CFDSolver/backend/ipc/service.py)), die Binärverträge ([`binary_buffers.py`](file:///G:/Datein/Projects/CFDSolver/backend/ipc/binary_buffers.py)) und [`foam_fast_io`](file:///G:/Datein/Projects/CFDSolver/backend/native_rust/foam_fast_io/Cargo.toml).  
> **Visuelle Zielreferenzen:** Siehe [`DESIGN_REFERENCE.md` Abschnitt 7](file:///G:/Datein/Projects/CFDSolver/frontend/design_reference/DESIGN_REFERENCE.md#L205).

```mermaid
flowchart LR
    M0["M0: Design-Freeze & 5 Ziel-Mockups (Erledigt)"] --> M1["M1: Crate-Fundament, IPC/IO & CAD-Viewport"]
    M1 --> M2["M2: Physics X-Ray, Node-Graph & BC-HUD"]
    M2 --> M3["M3: Post-Processing, Solve & Live-SHM"]
    M3 --> M4["M4: Compare, SI-Calc, LIC & Opt-DAG"]
```

### 6.1 Geplante modulare Crate-Architektur (`frontend/cockpit_rs/`)
Gemäß `AGENTS.md` Regel 6 bleibt jede Rust-Datei fokussiert und strikt `< 800` Zeilen groß:

| Pfad / Modul | Verantwortung |
| :--- | :--- |
| `Cargo.toml` | Direktes `rlib`-Linking gegen `../../backend/native_rust/foam_fast_io`; reale, zueinander kompatible crates.io-Releases (`eframe`, `egui`, `egui_plot`, `wgpu`, `glam`, `bytemuck`, `serde`, `serde_json`, `rhai`, `thiserror`) |
| `src/main.rs`, `src/app.rs` | Natives Windows-Fenster, reaktiver Event-Loop (`ControlFlow::Wait`, 0 % Idle-GPU), Obsidian/Carbon-Theme, Workspace-State |
| `src/ipc/` (`client.rs`, `protocol.rs`, `revision.rs`) | Absturzsicherer NDJSON-Subprozess-Client für `python -m backend.ipc.service`, strikte `stdout`/`stderr`-Trennung, `job.cancel`, `RevisionClock` |
| `src/io/` (`binary_buffers.rs`, `shm_consumer.rs`, `project.rs`) | Zero-Copy-Reader exakt nach `backend/ipc/binary_buffers.py` (`CFDGEO01`, `CFDMSH02`), `foam_fast_io::ShmFieldRing`-Consumer (`CFDFLD03`), Git-freundliches `project.toml` |
| `src/state/` (`model.rs`, `spatial_rules.rs`, `workflow_graph.rs`) | Single-Source-of-Truth-Modell für Block-Stack + Node-Graph, `SmartSpatialRuleSynth`, Overlap-Audit |
| `src/render/` (`viewport.rs`, `camera.rs`, `colormaps.rs`, `picking.rs`, `gizmos.rs`, `shaders/*.wgsl`) | Reverse-Z (`Depth32Float`, `GreaterEqual`, Clear `0.0`), Camera-Relative `f64 → f32`, CAD MatCap/Cavity, X-Ray Previz, Unlit Scientific Oklab LUTs, Capped Section Cuts, `R32Uint`-Picking, Surface-LIC, A/B-Diff |
| `src/ui/` (`top_bar.rs`, `block_stack.rs`, `outliner.rs`, `node_graph.rs`, `bc_hud.rs`, `plots.rs`, `solve_drawer.rs`, `compare_hud.rs`, `command_palette.rs`) | Workflow-Tabs, kompakter nTop-Block-Stack (nur aktive Blöcke), Outliner + Inspector, bidirektionaler Node-Graph, 3D-BC-HUD, Engineering-Plots, `Ctrl+K`-Palette & Pie-Menu |
| `src/calc/` (`si_units.rs`, `rhai_console.rs`) | 7-Exponenten SI-AST-Typprüfer (`[kg, m, s, K, mol, A, cd]`) + Rhai-Konsole für abgeleitete GPU-Felder |

### 6.2 Meilensteine & Abnahmekriterien (Definition of Done)

#### **M0 — Design-Freeze & Ziel-Mockups (Abgeschlossen)**
* [x] 5 verbindliche UI-Zielbilder (`target_setup_matcap.jpg`, `target_physics_xray_graph.jpg`, `target_solve_bl_zoom.jpg`, `target_post_slice_plots.jpg`, `target_compare_zen_wipe.jpg`) unter `frontend/design_reference/assets/` gesichert.
* [x] Bestätigte Paletten- & Colormap-Festlegungen (`#111217` *Deep Obsidian*, sequenzielles *Aero* `#050B2E → #004AFD → #DFE5EB`) widerspruchsfrei in `DESIGN_REFERENCE.md` und `palettes.json` verankert.
* [x] Frontend-Roadmap (`M0 → M4`) und erweiterte Interaktions-Spezifikation (X-Ray Previz, Workflow-/Optimierungs-Node-Graph, kontextsensitive 3D-BC-HUD-Callouts) dokumentiert.

#### **M1 — Fundament, Echte Backend-Brücke & Erster Lauffähiger 3D-Viewport (Abgeschlossen)**
* [x] Cargo-Crate `frontend/cockpit_rs/` anlegen und direkt gegen `backend/native_rust/foam_fast_io` (`rlib`) linken.
* [x] Zero-Copy-Reader für `CFDGEO01` & `CFDMSH02` exakt nach `backend/ipc/binary_buffers.py` implementieren + **Python↔Rust Byte-Parity-Unit-Test**.
* [x] Robusten NDJSON-IPC-Client für `python -m backend.ipc.service` bauen (`system.hello`, `schema.get`, `geometry.import`, `job.cancel`, `stderr`-Log-Stream, `RevisionClock`).
* [x] Obsidian/Carbon-Shell umsetzen: Top-Bar (`CAD & Domain | Meshing | Physics | Solve | Post | Compare` + `Run Solver`), linker kompakter nTop-Block-Stack (dynamisch aus `schema.get`, nur aktive Blöcke + `+ Add Block / Ctrl+K`), rechter Outliner + Patch Inspector, angedockte 26px-Viewport-Kopfleiste, klickbares 3D-XYZ-Gizmo, Scale-Jump-Leiste (`5m | 300mm | 4mm | 60µm | 1µm`).
* [x] Core `wgpu`-Viewport (DX12/Vulkan, `ControlFlow::Wait` für 0 % Idle-GPU): Reverse-Z, Camera-Relative `f64 → f32`, Studio-Vignette-Hintergrund (`#24262D → #15171C`), endloses Reverse-Z-Grid, CAD MatCap + Cavity + extrahierte Crease-/Boundary-Kanten (Offene-Kanten-Warnung), asynchrones 1×1 `R32Uint` GPU-Picking.
* **Abnahme M1:** App kompiliert & startet nativ unter Windows, lädt eine echte `.stl`/`.step` über `geometry.import`, Klick auf ein Patch hebt es in `#004AFD` hervor und zeigt Audit-/Patch-Daten im Inspector, `cargo test` grün, 0 % GPU-Last im Stillstand.

#### **M2 — `Physics`-Workspace: X-Ray-Previz, Bidirektionaler Node-Graph, Spatial BC Rules & 3D-BC-HUD (Abgeschlossen)**
* [x] **X-Ray & Volumen-Previz:** Fresnel-X-Ray-Pass für äußere Hüllen, semantisch gefärbte Fluid-/Solid-Volumen (`#004AFD` / `#FEC40B`) und GPU-instanzierte 3D-Pfeile für Ein-/Auslässe, CHT-Wärmeflüsse und MRF-Rotationen vor dem Solver-Start (`src/render/previz.rs`, `previz_shaders.wgsl`).
* [x] **Click-to-Author Spatial BC Rules + Live-DSL:** Patch-Klick → `SmartSpatialRuleSynth` erzeugt topologie-unabhängige Regel + editierbare Spatial-Rule-DSL aus `CAEVisOpus55Max.txt` (`src/state/spatial_rules.rs`, `rule_dsl.rs`); `FaceStyle`-SSBO färbt Treffer in `#004AFD` und Regel-Überlappungen sofort in Warnrot (`#EF233C`).
* [x] **Kontextsensitive 3D-HUD-BC/IC-Callouts (`Overlays: Off / On / BCs`):** Dezente Anker-Pins am Patch-Schwerpunkt im Ruhezustand; Aufklappen zu einer kompakten 3D-Leader-Karte (`Inlet_01 · v = 45.0 m/s · T = 850 K`) bei Hover, Selektion oder `Overlays: BCs` mit Screen-Space-Kollisionsvermeidung (`src/ui/bc_hud.rs`).
* [x] **Bidirektionaler Workflow- & Multiphysik-Node-Graph (Bottom Drawer):** Synchronisiert auf demselben Datenmodell wie der linke Block-Stack (`CAD → HexCore+BL → aktive Physik-Module → Coupled FVM Matrix → Live SHM Ring`), inkl. `Node Inspector` rechts unten (`Aitken-Delta2`, `R_contact`, gekoppelte Ports) und realer Materialdatenbank aus `resources/materials_db/*.json` (`src/state/workflow_graph.rs`, `src/ui/node_graph.rs`, `src/ui/node_inspector.rs`, `src/io/materials.rs`).
* [x] **3D-Domain- & Actor-Gizmos (inkl. Spickzettel-Physik):** Farfield-Box (Vielfache von $L$, `¼L`-Snap, Blockage-Ratio), MRF-Rotorzone ($U_{\text{tip}}, M_{\text{tip}}, M_{\text{hel}}, \text{BPF}$), DPM-Spray-Kegel (Rosin-Rammler $\bar{X}$), FWH-Mikrofone (Gutin-OASPL) und anisotrope poröse Hauptachsen (Darcy-Widerstandstensor $\mathbf{D}$) (`src/state/gizmos.rs`).
* **Abnahme M2:** Jede Änderung im Block-Stack aktualisiert den Node-Graph unmittelbar (und umgekehrt); X-Ray-Modus zeigt innere Volumen + Richtungspfeile + perspektivisches Reverse-Z-Grid klar lesbar; Regel-Overlap triggert rotes Highlight + Audit-Meldung; 15/15 Unit-Tests + Live-IPC-Paritätstest grün; Screenshots visuell gegen `target_physics_xray_graph.jpg` & `target_setup_matcap.jpg` verifiziert.

#### **M3 — `Post-Processing` & `Solve`: Unlit Scientific LUTs, Capped Cuts, Line-Probes & Live-SHM (Abgeschlossen)**
* [x] **Unlit Scientific Colormap-Pipeline (ohne ACES-Tonemapping):** 256×1 Oklab-LUTs (`Inferno`, `Ampel`, `Aero`, `Grün–Weiß`, `Dark Ember`, `Fire`, `Moreland Cool-Warm`, `Viridis`, `Cividis`, `Schlieren`, `Twilight`), umschaltbar zwischen stufenlos und diskreten Iso-Bändern (z. B. 16 Stufen) + dünnen Iso-Linien, automatischer kollisionsfreier `NaN`-Signalfarbe (`pick_signal_color`) und diagonaler OOR-Schraffur (`src/render/colormaps.rs`, `scientific.rs`, `scientific_shaders.wgsl`).
* [x] **Geschlossene Schnittebenen (Section Cuts):** Clipping-Ebene mit Amber-Kante (`#FEC40B`), schraffierter Innenansicht, interaktivem 3D-Ebenenrahmen und `Origin Y` / `X/Y/Z`-Steuerung (`src/ui/post_drawer.rs`).
* [x] **3D Line-Probe Rake & Synchronisierte `egui_plot`-Charts:** 3D-Sonde `pA ↔ pB` in Vibrant Pink (`#FC75B4`), live gekoppelt an `Cp(x/c)` (invertierte Y-Achse) und `u+(y+)` gegen viskose Unterschicht & Log-Law (`k = 0.41`) inkl. vertikaler bitgenauer Legende (`src/state/post_state.rs`, `src/ui/post_drawer.rs`).
* [x] **`Solve`-Workspace & Qualitäts-Inspektor:** Flache Pro-Zelle-Qualitätsfärbung (`@interpolate(flat)` + Acid-Lime-Defektzellen-Callout `#B9F500`), 3 Qualitäts-Histogramme (`Non-Orthogonality`, `Skewness`, `Aspect Ratio`), `CFDMSH02`-Ingester, log10-Residuenplot & Live-Telemetrie + `ShmFieldRing`-Anbindungspunkt (`src/state/solve_state.rs`, `src/ui/solve_drawer.rs`).
* [x] **M2-Feedback & Ergonomie-Upgrade:** Gleichmäßiges X-Ray-Glas (`0.14` + schmale Kontur), eindeutige Strömungs-/Wärmeflusspfeile inkl. Legende, verständlichere Block-Stack-Karten (Rollen-Badges, Vektor-Chevrons, Offline-Parameter, lesbare BC-Chips) sowie interaktiver 3D-`ViewCube` + `Home`-Button (`src/ui/viewcube.rs`, `block_stack.rs`).
* **Abnahme M3:** `21/21` Unit-Tests + Live-IPC-Paritätstest grün (`0` Warnungen); Screenshots (`Physics`, `Post`, `Solve`) visuell gegen `target_*.jpg` verifiziert.

#### **M6 — Vollständige 26-Endpunkt-Backend-Anbindung, 17 Profi-Module & Reset-Steuerung (Abgeschlossen — Frontend)**
* [x] **Typisierte IPC- & Zero-Copy-Anbindung (`src/ipc/protocol_ops.rs`, `client.rs`, `state/backend_session.rs`, `src/app_backend.rs`):** Alle 26 Endpunkte von `backend/ipc/service.py` direkt aus dem Cockpit bedienbar (`CAD-Import`, `GLOBE Preview`, `mesh.generate` + `CFDMSH02`/`polyMesh`, `case.validate`/`generate`, `solver.start`/`multiphysics`/`write_now`/`stop`/`abort`, `results.list_times`/`list_fields`/`load` + `Open Case...`, `optimization`/`jobs`).
* [x] **Live Python↔Rust E2E-Pipeline-Test (`tests/backend_ipc_parity.rs`):** Verifiziert `materials.list` → `physics.capabilities` → `optimization.capabilities` → `geometry.import` → `geometry.preview_globe` (inkl. `tau_w_surf: Vec<[f64; 3]>` Fix!) → `mesh.generate` (`CFDMSH02`) → `case.validate` → `case.generate` → `results.list_times`/`list_fields`/`load` (7D SI-Dimensionen).
* [x] **17 Profi-Module & Reset-Funktionen (`src/state/physics_catalog.rs`, `physics_catalog_ext.rs`, `module_config_modal.rs`):** Neu ergänzt: `Numerics`, `OperatingConditions`, `MovingMesh`, modellspezifische Konstanten (`k-omega SST`, `k-epsilon`, `SA`, `Transition SST`, `LES/DES`), `Energy`-Thermophysik, tiefere Optionen (`Radiation`, `Multiphase`, `Species`, `Battery`, `Structural`) sowie `Reset Tab`, `Reset Module Defaults`, `Reset Solver`, `Reset Mesh` und `Reset All`.
* [x] **Backend-Übergabe aktualisiert:** `FRONTEND_REQUIREMENTS_ON_BACKEND.md` (Paket 3.C) und `COMMUNICATION_BACKEND_FRONTEND.md` (`[2026-12-21]`) mit 5 konkreten `service.py`-Lücken & 6 neu eingeforderten Modulen/Endpunkten (`Numerics`, `OperatingConditions`, `MovingMesh`, `SurfaceMonitors`, `materials.upsert`, `Expressions`).
* **Abnahme M6:** `37/37` Unit-Tests + `2/2` Live-E2E-Backend-Tests grün (`0` Warnungen); alle `.rs`-Dateien `< 800` Zeilen; 4 neue Screenshots (`CAD`, `Solve`, `Post`, `Viscous Modal`) visuell verifiziert.

#### **M5 — Ansys-konforme Modulkonfiguration, Rechtsklick-Kontextmenüs & How-To-UX (Abgeschlossen — Frontend)**
* [x] **14 Ansys-inspirierte Physik-Module (`src/state/physics_catalog.rs`, `src/ui/module_config_modal.rs`):** Vollständiges deklaratives Schema (erweiterbares `VisibleIf` mit `param_eq` / `param_in` / `param_bool_true` + `tab`/`group`-Metadaten), u. a. **`Viscous`** (14 Varianten + alle 13 exakten `k-omega SST`-Konstanten inkl. `Alpha*_inf`, `Beta_i`, `Prandtl #`, `Curvature`/`Corner`/`Kato-Launder`) und **`Energy`** (alle 7 thermischen Wand-BC-Modi inkl. `Heat Flux`, `Temperature`, `Convective Heat Transfer`, `Radiation`, `Mixed`, `Coupled (CHT)`, `System Coupling`, **Shell Conduction**, **Solidification & Melting**).
* [x] **Durchgängige Rechtsklick-Kontextmenüs (`src/ui/context_menu.rs`):** Im 3D-Viewport/auf Patches (GPU-Pick bei schnellem Rechtsklick ohne Drag — Right-Drag-Pan bleibt erhalten), im Block-Stack, im Scene Outliner und im Coupling Graph — inkl. direkter Thermal-/Flow-BC-Zuweisung und Shell-Conduction-Toggle.
* [x] **Interaktiver How-To & Workflow Guide (`src/ui/howto_modal.rs`, `F1` / `? How-To`):** 4 Tabs (`6-Step Workflow` mit Live-Sprüngen, `Mouse & Shortcuts`, `UI Panels`, `Ansys -> CFDSolver`).
* [x] **Backend-Übergabe dokumentiert:** `FRONTEND_REQUIREMENTS_ON_BACKEND.md` (Paket 3.B) und `COMMUNICATION_BACKEND_FRONTEND.md` (`[2026-12-21]`) mit allen Schema-/IPC-/CaseGenerator-Anforderungen und Verweis auf `frontend/design_reference/assets/AnsysOptions/`.
* **Abnahme M5:** `32/32` Unit-Tests + Live-IPC-Paritätstest grün (`0` Warnungen); alle `.rs`-Dateien `< 800` Zeilen; Modals (`Viscous`, `Energy`, `How-To`) per Screenshot verifiziert.

#### **M4 — `Compare`, SI-Field-Calculator, Surface-LIC, Optimierungs-DAG & Persistenz (Weitgehend abgeschlossen)**
* [x] **7-Exponenten SI-Field-Calculator (Pure-Rust AST):** Parser prüft Dimensionen vorab (`p + 0.5 * dot(U, U)`-Guard mit Korrekturhinweis) und lädt gültige abgeleitete Felder direkt als GPU-Buffer in den Viewport (`src/calc/si_units.rs`, `si_eval.rs`; externe Rhai-Skripting-Konsole optional nachrüstbar).
* [x] **`Compare`-Workspace & Zen-Inspect (`Shift+Space`):** Automatischer Zen-Modus (inkl. `Panels`-Rückkehrbutton), interaktiver A/B-Wipe-Viewport, GPU-Differenz-Shader ($\Delta\phi = \phi_B - \phi_A$ auf strikt bei `0` zentrierter Moreland-LUT), 11-Tap-Surface-LIC, KPI-Deltas ($\Delta C_d$, $\Delta p_0$, $\Delta T_{\max}$, $\eta$), 6-Sektor Radial-Pie-Menu & monoton sortiertes Pareto-Front-Mini-Chart (`src/state/compare_state.rs`, `src/ui/compare_hud.rs`).
* [ ] **Optimierungs-DAG-Erweiterung (Phase-4-Vorbereitung):** Frontend-`Opt Loop`-Node-Stub im Graph vorhanden; NURBS/SIMP-Morphing, Zielfunktionen, Nebenbedingungen und Adjoint-/MMA-Schleifen folgen gekoppelt ans Backend in Phase 4.
* [x] **Git-freundliche Projekt-Persistenz:** Deterministischer Serializer/Parser für deklarativen Projekt-Intent (`project.toml` in `src/io/project.rs` + `File -> Save project.toml...`); ableitbarer Binär-Cache (`.mphys`) bleibt getrennt.
* [x] **M4 Visual-Polish & Z-Fighting-Fix:** Skaleninvarianter Reverse-Z-Pull für Edges/Gizmos, Grid-Tiefe ohne Depth-Write + Root-Offset, stumpfe Endkante an der Demo-Schaufel, gefüllte Oklab-Schnittebene mit Amber-Rahmen, baryzentrisches Zell-Wireframe im `Solve`-Tab, geglättete Skewness-Verteilung, getrennte `Flow In`/`Heat Flux`-Pfeile, nummerierter `Simulation Setup`-Block-Stack mit sichtbaren Slider-Tracks & umbrochener DSL-Vorschau.
* **Abnahme M4:** `25/25` Unit-Tests (inkl. SI-Calculator, A/B-Delta, Pareto-Monotonie & `project.toml`-Roundtrip) + Live-IPC-Paritätstest grün (`0` Warnungen); alle 5 Workspaces (`CAD`, `Physics`, `Solve`, `Post`, `Compare`) per Screenshot gegen `target_*.jpg` verifiziert.

#### **M7 — Backend-v0.3.1-End-to-End-Verdrahtung im Rust-Cockpit (Abgeschlossen — `855d850`)**
* [x] **Support-Badges & Schema-Sync (`system.hello` / `schema.get`):** Handshake prüft `schema_version: "0.3.1"` und `feature_support_matrix`; alle `>= 24` Module zeigen ihren Backend-Status klar als Badge (`SUPPORTED` / `PLANNED` / `UNSUPPORTED`).
* [x] **Custom Material Editor (`materials.upsert`):** Direkte Bearbeitung und Persistenz eigener Materialien inkl. orthotropem Wärmeleitfähigkeitstensor `k` und Sutherland-Parametern.
* [x] **Asynchroner Solver + Live-SHM (`solver.start` / `jobs.status`):** Nicht-blockierender `native_cpp20`-Start (`async: true`, `write_results: true`) mit direkter Übernahme von `shm_ring_name` und kontinuierlichem Status-Polling über `jobs.status`.
* [x] **Binärer Feld-Import (`CFDFLD01` in `results.load`):** Zero-Copy-Verarbeitung großer Felder über den 52-Byte Little-Endian Header (`<8sIQI7i`, tatsächliche Größe 52 Byte statt Docstring-Angabe 48 Byte).
* [x] **Vollständige Setup- & Mesh-Payloads (`case.validate` / `case.generate` / `mesh.generate`):** Durchleitung von `module_configs`, `numerics`, `operating_conditions`, `surface_monitors` und reichen `patches` (`thermal_bc_mode`, `shell_conduction`, `spatial_rule_dsl`) sowie `inflation`, `farfield_padding` und Anzeige von `min_ortho_quality` / `mean_ortho_quality`.
* [x] **In-Situ Slice/Probe (`post.insitu_slice`):** Schnittebenen- und Probe-Abruf direkt vom Backend ohne vollständiges Laden des 3D-Volumens in den GPU-VRAM.
* [x] **Backend Expression Check (`expressions.validate`):** Serverseitige Validierung von Rand-/Quellterm-Expressions zusätzlich zur lokalen 7D-SI-Prüfung.
* **Abnahme M7:** `44/44` Unit-Tests (`0,01 s`) + `3/3` Live-Python↔Rust-E2E-Tests (`7,38 s`) inkl. `live_backend_v031_full_magic_contract` grün (`0` Compiler-Warnungen); alle `.rs`-Dateien `< 800` Zeilen; Screenshots (`Material Editor`, `Viscous Modal`, `Solve`, `Post`) visuell geprüft; Commit `855d850` auf `origin/main` gepusht.

#### **M8 — Echte Live-Daten, SHM-Streaming, A/B-Compare & Projekt-Import (Abgeschlossen)**
* [x] **M8.1 — Live-SHM-Consumer (`CFDFLD03`):** `src/io/shm_consumer.rs` für lockfreies Polling (`list_fields`, `read_field_typed` für `"T"`/`"p"`/`"U"` & `"residuals"`), Live-Viewport-Update und Verankerung des Acid-Lime-Defektzellen-Callouts auf `worst_cell_center`.
* [x] **M8.2 — In-Situ-3D-Overlay, echte Probe-Plots & 3D-`U`-Glyphen:** Rendern realer `post.insitu_slice`-Punkte/`field_values`/`s_norm` (`case_dir`), Befüllung von `Cp(x/c)`/`Tw(x/c)`/`|U|` aus Backend-Daten und GPU-instanzierte 3D-Geschwindigkeitspfeile (`previz_vectors.rs`).
* [x] **M8.3 — Echtes A/B-`Compare`:** `Load Run A` / `Load Run B` über `CFDFLD01` sowie Anbindung an `results.compute_kpis` und `results.diff_fields` (inkl. Cross-Mesh-Diff).
* [x] **M8.4 — `Open project.toml...`, `refinement_zones`-UI & Display-Units:** Rückwärtskompatibles `project.toml` v2, UI-Liste für lokale Verfeinerungszonen im `Meshing`-Panel und Anzeigeeinheiten (`K <-> degC`, `Pa <-> kPa/bar`, `m <-> mm/um`) bei strenger SI-Übergabe.
* [x] **M8.5 — Phase-4-Optimierungs-Live-Telemetrie:** Pollen von `telemetry.history` inkl. Live-Pareto-Punkten (`objective_1`/`objective_2`) und Konfigurationsfeldern (`Mode`, `Design Mapping`, `Max Iters`).
* **Backend-Abhängigkeit (erfüllt):** Paket 3.D (v0.3.2) bestätigt (inkl. `post.insitu_slice`, live `CFDFLD03`-SHM in `native_cpp20`, `multiphysics_cpp20`-Parität, `results.compute_kpis`, `results.diff_fields`, `quality_report.worst_cell_center`, `telemetry.history`-Pareto-Monitore und Hygiene-Fixes) — siehe [FRONTEND_REQUIREMENTS_ON_BACKEND.md](FRONTEND_REQUIREMENTS_ON_BACKEND.md) und [COMMUNICATION_BACKEND_FRONTEND.md](COMMUNICATION_BACKEND_FRONTEND.md).
* **Abnahme M8:** `52/52` Unit-Tests (`0,02 s`, inkl. Live-Windows-OS-SHM-Roundtrip) + `4/4` Live-Python↔Rust-E2E-Tests (`16,94 s`) inkl. `live_backend_v032_paket3d_full_m8_contract` grün (`0` Compiler-Warnungen); alle `.rs`-Dateien unter `src/` `< 800` Zeilen; 4 Screenshots (`Meshing`, `Post`, `Compare`, `Solve`) visuell geprüft.

#### **M9 — 3D-Visualisierung, Iso-Surfaces, Streamlines, Wandgradienten-Sonden, Reporting & NX-`.prt`-Integration (`Abgeschlossen & verifiziert (M9)`)**
* [x] **Volumen-Visualisierung (`VolumeGrid3D` / `CFDVOL01`):** GPU-3D-Textur-Raymarching (`Rgba8Unorm`, 4 Transfer-Presets, front-to-back Beer-Lambert) inkl. Vorbereitung für `post.volume_grid` (52-Byte LE-Header `<8sI3I6fI`).
* [x] **Iso-Surfaces (Marching Tetrahedra / `post.isosurface`):** 3-Slot-Iso-Flächen-Extraktion (6-Tet Kuhn-Zerlegung, Sekundärfeld-Einfärbung, Lit-Glass vs. Unlit LUT) sowie Schnittstelle für exakte Backend-Extraktion (`CFDGEO01` + `CFDFLD01`).
* [x] **3D-Stromlinien (RK4 / `post.streamlines`):** Parallel-transportierte Crossed-Ribbons aus 4 Seed-Modi (`Inlet Rake`, `Leading Edge`, `Selected Patch`, `Section Plane`) mit animierten Flow-Pulsen.
* [x] **CAD-gesnappte Spline- & Wandgradienten-Sonden (`post.wall_probe` / `post.spline_probe`):** Zentripetale Catmull-Rom-Splines & BL-Normal-Rakes mit Oberflächen-Projektion, wandnormalen Gradienten 2. Ordnung (`dT/dn`, `q_w`, `htc`, `tau_w`, `dT/ds`, `dp/ds`), Trapez-Linienintegral und synchronisiertem 3D-Hover-Cursor.
* [x] **Editierbare Presets, Animation Bar & Report-Export:** Look-Presets (`Eng. Unlit`, `Thermal Plume`, `Aero Flow`, `Mesh QA`), `Field Palette Defaults` inkl. `project.toml` v3 (`[[field_presets]]`), schwebende Animationsleiste (`Flow Pulses`, `Transient`, `Plane Sweep`, `Iso Sweep`, `Turntable`) sowie selbstständige `.html`-, `.md`-, `.csv`- und `.png`-Reports (Inline-SVG + Base64-PNG).
* [x] **Siemens NX `.prt`-Parser-Integration (`BladeRev1CFD.prt`):** Automatischer `source_unit="m"`-Guard in `IpcClient::request_geometry_import`, `--cad`-CLI-Flag, `File -> Load Sample CAD`-Menü (`BladeRev1CFD.prt`, `BladeRev1CFD.obj`, `BladeFullRev1CFD.stp`) und Live-E2E-Test `live_backend_prt_parser_import_bladerev1cfd` (`18` JT-Bodies, SI-Metre-Skalierung).
* **Backend-Abhängigkeit:** Aufbauend auf `v0.3.2` (`045d4f7`) mit sofort lauffähigen clientseitigen 3D-Fallbacks; Paket-3.E-Endpunkte + `.prt`-Doppelskalierungs-Fix sind in [FRONTEND_REQUIREMENTS_ON_BACKEND.md](FRONTEND_REQUIREMENTS_ON_BACKEND.md) und [COMMUNICATION_BACKEND_FRONTEND.md](COMMUNICATION_BACKEND_FRONTEND.md) angefordert.
* **Abnahme M9:** `73/73` Unit-Tests (`0,08 s`) + `5/5` Live-Python↔Rust-E2E-Tests (`22,58 s`, inkl. `live_backend_prt_parser_import_bladerev1cfd`) grün (`0` Compiler-Warnungen); alle `.rs`-Dateien unter `src/` `< 800` Zeilen (`binary_buffers.rs`: 793, `app.rs`: 779, `volume_grid.rs`: 774); visuelle Audits auf Demo-Blade, **`BladeRev1CFD.prt`** (5 Modi) und **`BladeRev1CFD.obj`** (61.660 Tris, HTML-Report `580 KB`, 3 SVGs, Base64-PNG, 0 Non-ASCII) bestanden.

#### **M10 — Design- & UX-Perfektion (`Abgeschlossen & verifiziert (M10)`)**
* [x] **Wave 1 — Visuelle & Rendering-Korrekturen:**
  * Post-Viz- & Spline-Overlays strikt auf `WorkspaceTab::Post` begrenzt (`render/viewport.rs`, `app.rs`) — null geleakte Nadeln/Diamanten in `Meshing`, `Solve` und `Compare`.
  * Echtes GPU-Patch-Ausblenden über `FACE_STYLE_HIDDEN_BIT = 0x8000_0000` mit Naga-uniformer `fwidth`-Auswertung vor `discard` (`state/spatial_rules.rs`, `render/shaders.wgsl`, `render/scientific_shaders.wgsl`, `state/mod.rs`, `app.rs`).
  * Outliner mit Vektor-Auge (offen / durchgestrichen), `Show All`, `Isolate` & Filter-Feld bei `> 6` Patches (`ui/outliner.rs`, `ui/context_menu.rs`).
  * ViewCube-Politur mit Foreshortening-Label-Gate (`nv.z >= 0.24`) und screen-verankerter RGB-Triade links unten ohne Textüberlappung (`ui/viewcube.rs`).
  * `How-To`-Modal mit dynamischer Scroll-Höhe, reinem ASCII, erweiterten Shortcuts, `Order::Foreground` + `ctx.move_to_top(...)` (`ui/howto_modal.rs`) sowie universellem Modal-Scrim (`ui/toasts.rs`).
  * Glass-Carbon getönte Node-Header mit 2px-Akzentstreifen im `Multiphysics Coupling Graph` (`ui/node_graph.rs`).
  * `Solve`-Inspektor verbreitert (`308 px`), vollständiges `cfd_cockpit_residuals`-SHM-Eingabefeld (`136 px`), interaktive 16-Bin-Histogramm-Hover-Tooltips & ASCII-`omega`-Legende (`ui/solve_drawer.rs`).
  * Ausgeglichenes 2×2-`Look Presets`-Raster, ruhige deaktivierte Buttons, Animation-Bar-Tooltips (`ui/post_viz_cards.rs`) & eingeklapptes `Legacy Line Rake` (`ui/post_drawer.rs`).
  * `Compare`-Umschalter `Wipe | Split` + `< A >` / `< B >`-Run-Cycler sowie globales `Tab`-Pie-Menu in allen Workspaces (`ui/compare_hud.rs`, `app.rs`).
* [x] **Wave 2 — Live-Themes (`T1`–`T6`), Achsen-Auto-Erkennung & 3D-Interaktion:**
  * Live UI-Theme-Switcher für alle 6 Triaden (`T1`–`T6` aus `palettes.json`, inkl. **`T1 Warm Editorial` Light Studio Mode**) mit Swatch-Vorschau unter `View -> Theme`, `--theme`-CLI-Flag & `project.toml`-Persistenz (`ui/theme.rs`, `ui/top_bar.rs`, `ui/viewport_chrome.rs`, `ui/block_stack.rs`, `io/project.rs`, `main.rs`).
  * Dominante-Achsen-Auto-Erkennung (`detect_dominant_axis`) in `state/post_state.rs`, `state/spline_probe.rs`, `render/volume_grid.rs`, `state/post_viz_state.rs` & `app_post_viz.rs` — Z-Achsen-Querschnittsschnitt auf echtem NX-`BladeRev1CFD.prt` automatisch korrekt ausgerichtet.
  * Neues Modul `src/app_ux.rs`: `Alt+1..6`, `H`, `G`, `X`, `Space`-Shortcuts, idle-sichere CPU-Raycast-Weltkoordinaten (`X/Y/Z`) in der Statuszeile, direkt ziehbarer 3D-`P1`-Schnittebenen-Handle und ziehbare 3D-Spline-Kontrollpunkte.
  * Neues Modul `src/ui/toasts.rs`: Auto-Expiring-Toast-Stack (max. 4, Klick zum Schließen), Active-Job-Cancel-Pill (`CancelActiveJob`) & Backend-`Reconnect` (`ReconnectBackend`) in `ui/top_bar.rs` / `app_backend.rs`.
* **Abnahme M10:** `79/79` Unit-Tests (`0,09 s`) + `5/5` Live-Python↔Rust-E2E-Tests (`14,26 s`, inkl. `live_backend_prt_parser_import_bladerev1cfd`) grün (`0` Compiler-Warnungen); alle `.rs`-Dateien unter `src/` strikt `< 800` Zeilen (max. `app.rs`: 788, `app_backend.rs`: 779, `block_stack.rs`: 724); 3 visuelle Audit-Durchläufe (Pass A: 11 Screenshots, Pass B: 6 Screenshots, Pass C: `m10c_howto.png`) über alle 6 Workspaces, Themes `T1`/`T3`/`T4`/`T5`, Modals und **`BladeRev1CFD.prt`** bestanden.

---

## 7. Nachfolgende Ausbaustufen aus dem M10 Live-App-Audit (`M11 → M13`, Stand: 2026-12-27)

> **Quelle:** Vollständiger Live-Vulkan- & Code-Audit in [`docs/APP_AUDIT_M10.md`](docs/APP_AUDIT_M10.md) (Übergabe an Backend: `Paket 3.F` in [`FRONTEND_REQUIREMENTS_ON_BACKEND.md`](FRONTEND_REQUIREMENTS_ON_BACKEND.md)).

#### **M11 — E2E-Stabilisierung, „Keine Demo-Lügen“ & Light-Theme-Reparatur (P0 — Kern abgeschlossen)**
* [x] **Contract-Sync & Robustheit:** `tol_rel` statt `target_residual` (`app_backend.rs`), kanonisches `domain_mode` (`internal_fluid`/`external_fluid`/`cht_coupled`/`solid_only` in `ui/block_stack.rs`), `awaiting_initial_cad`-Reset bei `geometry.import`-`RpcError`, `Reconnect`-Session-Cleanup, eindeutige PID+Sequenz-Temp-Dateien (`app_post_viz.rs`), `ShmConsumer` (`f32` + `f64`, Async-Retry-Backoff, Drop bei Stop/Abort in `io/shm_consumer.rs` & `app.rs`), `pending_methods`-TTL (15 s in `ipc/client.rs`).
* [x] **Schutz echter Simulationsdaten:** `.any(|&c| c != 0)`-Guard auf `tri_cell_id` (`app_backend.rs`, `app.rs`, `state/compare_state.rs`), `has_real_field` / `set_real_field` / `clear_real_field` schützt geladene OpenFOAM-/SHM-/Calc-Felder in `rebuild_field_buffers()` & `set_tab()` (`state/post_state.rs`, `state/mod.rs`, `ui/post_drawer.rs`), `ResultsLoaded` mappt `post.active_field`, `clear_for_real_run()` leert Demo-Residuen bei echtem Solver-Start (`state/solve_state.rs`), eindeutige `[Demo]`/`[Real]`-Badges (`solve_drawer`, `post_drawer`, `compare_hud`) & dynamische Block-Stack-Chips (`block_stack.rs`).
* [ ] *Offen in M11:* `boundary_fields`-Parsing in `ResultsLoaded` (Wandwerte getrennt von Zellwerten).
* [x] **Verlustfreies `project.toml` v4 (Kern) + `.set`/`.ip`-UI:** Neues Modul `src/app_project.rs` + `io/project.rs` speichert/lädt `module_params` (`f:`/`b:`/`s:`), `cad_path`, `case_dir`, `solver_mode`, `mpi_ranks`, `end_time`, `write_interval`, `target_residual`, `display_units`, `ui_theme`, `field_presets`, `refinement_zones` & `mesh` (rückwärtskompatibel zu v1–v3); `File -> Setup (.set) & Warm-Start (.ip)` verdrahtet an `setup.export`, `setup.import`, `results.export_ip`, `results.interpolate_fields` (`ipc/protocol_ops.rs`, `ipc/client.rs`, `ui/top_bar.rs`, `app_backend.rs`).
* [ ] *Offen in M11:* Vollständige Serialisierung von Spatial-Rules, Patch-BCs und Gizmo-Aktoren in `project.toml`.
* [x] **Light Theme (`T1`), Shortcuts, tote Controls & Responsive Layout:** Alle 8 verbliebenen Dateien auf `current_tokens(ctx)` + `ok_col`/`warn_col`/`err_col`/`info_col` migriert (`post_engineering_drawer`, `module_config_modal`, `material_editor_modal`, `node_inspector`, `compare_hud`, `bc_hud`, `viewcube`, `solve_drawer`, `toasts`, `top_bar`, `viewport_chrome`, `block_stack`); `if wants_kb { return; }` vor `Ctrl+K`/`Shift+Space`/`Ctrl+Z`/`Ctrl+Y` (`app_ux.rs`, nur `F1` global); `Clip Solid`, `Contours` (P1), `Compare::Split`-Divider, pausiertes Timeline-Scrubbing, pointer-blockierender Modal-Scrim, echtes Modal-Draft-Copy (`Apply & Close` vs. `Close`/`Esc`) & `Material Editor` Scroll-Höhe; responsive Header/Tabs/Status-Bar (`1600×960` & `960×600`), ViewCube-Label-Gate `0.40`; `app.rs` (`767` Z.) & `app_backend.rs` (`762` Z., Helfer nach `app_backend_payloads.rs`) unter `800` Zeilen refaktoriert.
* **Abnahme M11+M12-Kern:** `85/85` Unit-Tests (`0,06 s`, inkl. `f64`-SHM, `project.toml` v4, Real-Field-Guard, SI-Precedence, ViewCube-Gate) & Release-Build grün (`0` Compiler-Warnungen); alle `.rs`-Dateien unter `src/` `< 800` Zeilen (Max: `io/binary_buffers.rs` = 793); 7 Screenshots (`T1` Post/Physics-Modal/Solve/Compare/Materials, Dark Meshing mit `y+`-Rechner, Dark CAD ViewCube) visuell geprüft. Live-E2E `backend_ipc_parity`: `3/5` grün (`hello/schema/cfdgeo01`, `BladeRev1CFD.prt`, `mesh/case/results`); 2 Tests (`v031`, `v032`) scheitern aktuell im parallelen Backend-WIP (`cfd_solver_native status=-20: FaceClass::invalid encountered`).

#### **M12 — Echtes Pre-Processing, GPU-Solver-Wiring & Paket-3.E-3D-Post-Processing (P0/P1 — teilweise abgeschlossen)**
* [x] **M12-Kern (bereits umgesetzt):**
  * **SI-Calculator & Parser-Fixes (`calc/si_units.rs`, `calc/si_eval.rs`, `ui/compare_hud.rs`):** `-2^2 == -4.0`, `2^-3 == 0.125`, `2^3^2 == 512.0`, Ablehnung von `2^T` und `U+3`, Funktionen `y`, `z`, `ln`, `exp`, `sin`, `cos` sowie `evaluate_derived_field_with_loaded(...)` auf echten `T`/`p`/`U`-Feldern.
  * **3D-Post-Korrekturen (`render/marching_tetrahedra.rs`, `render/post_viz.rs`, `render/viewport.rs`, `ui/post_viz_cards.rs`):** Skalenrelatives `area2_eps` für µm-Netze, `Arc<VolumeGrid3D>` ohne per-Frame-Deep-Clone, korrekte Zeichenreihenfolge (opake `streamlines` vor transluzenten `extra_slice`/`iso`), dynamische Iso-Grenzen bei geladenen Feldern.
  * **Material-Übergabe & Meshing-UX (`app_backend.rs`, `ui/solve_drawer.rs`):** `fluid_material`/`solid_material` an `case.generate`, `Solver Controls` & `Phase-4 Optimization` strikt auf `WorkspaceTab::Solve` begrenzt, gekoppelter `y+ <-> 1st Layer Calculator` (Schlichting) auf `WorkspaceTab::Meshing`.
* [ ] **Per-Patch BCs, Cell Zones & Initialisierung:** Per-Patch-Flow-/Thermal-/Shell-Datenstruktur (statt globalem `Energy`-Broadcast), `Cell Zone Conditions` (Multi-Region Fluid/Solid Materialien, Quellterme, Porös, MRF) und Flow-Initialisierung / Region-Patching.
* [ ] **Hardware/GPU & Physik-Durchgängigkeit:** `physics.capabilities` auswerten (`backend_mode` CPU/CUDA, VRAM-Limits, `Coupled 4x4/5x5`, `JFNK`, `Harmonic Balance`, `autosave_every`, `monitor_stop_*`) und alle aktiven Module an `native_cpp20` & `multiphysics_cpp20` übergeben.
* [ ] **Paket-3.E-Verdrahtung & Rest-Post-Processing:** Alle 6 Endpunkte (`post.volume_grid`, `isosurface`, `streamlines`, `wall_probe`, `spline_probe`, `transient_manifest`) live anbinden; dynamische Feldliste; Reverse-Z-Depth-Occlusion für Volume-Raymarching, BVH für Hover-Raycast; echte Daten & UTF-8 im HTML-Report.

#### **M13 — CAE-Profi-Workflows, Material-Creator & Desktop-Ergonomie (P1/P2)**
* [ ] **Material-Browser & Material-Creator:** Durchsuchbare Materialdatenbank (`Fluids`, `Solids`, `Real-Gas`, `Mixtures`, `Phase-Change`), Klonen/Editieren bestehender Materialien, Live-$c_p(T)$/$\mu(T)$/$k(T)$/$\rho(T,p)$-Kurvenplots (`egui_plot`), NASA-7/Sutherland/Peng-Robinson/3×3-Anisotropie & Thermodynamik-Checks.
* [ ] **Solve & Post Produktivität:** Live-Monitor-Plots (`Cd`, `Cl`, `Δp0`, `T_max`, `mass_imbalance`), Run-Log-Viewer, Surface-/Volume-Integrals, Scalar-Threshold, Video-/PNG-Sequenz-Export, Volumennetz-Slicing im `Meshing`-Tab.
* [ ] **AnsysOptions-Subdialoge & Ergonomie:** `WJ-BSL-EARSM`/GEKO, Multiphase `Phases`/`Interaction`, DPM `Injections...`, Battery `Conductive Zones`/`Contacts`, HEX `Define...`, Species-Mechanismus-Picker, alle 24 Backend-Module; vollständiges Undo/Redo, Dirty-Exit-Guard, Drag-and-Drop, Multi-Patch-Auswahl, `hovered_patch`-Highlight, konsistente `DisplayUnitPrefs`, Parametric-DOE & volle Phase-4-Optimierungs-UI.

---

## 8. Architektur-Leitfaden: Material Library & Creator („Material Studio“) im Rust-Cockpit (`frontend/cockpit_rs/`, Stand: 2026-12-29 — **Kern & UI umgesetzt**)

> **Ziel:** Ablösung des bisherigen starren Einzelformulars ([`material_editor_modal.rs`](file:///G:/Datein/Projects/CFDSolver/frontend/cockpit_rs/src/ui/material_editor_modal.rs)) durch ein vollwertiges **Engineering-Data-Studio** in **Ansys-Mechanik-Tiefe** und **gleichwertiger Fluid-/Multiphysik-Tiefe** — inklusive 4 Eingabemodi, animierter Hover-Erklärungen, Experiment-Curve-Fitting und eingebautem Stoff-Simulator (Backend-Gegenstück: [`SUGGESTIONS_BACKEND.md` §19](SUGGESTIONS_BACKEND.md)).

### 8.1 Layout & UI-Struktur (3 Bereiche, 100 % `current_tokens`-themed für `T1`–`T6`)
1. **Linke Spalte — Durchsuchbare Material-Bibliothek & Ansys-artige Eigenschafts-Toolbox:**
   * **Tab 1 (`Library`):** Filter (`All | Gas | Liquid | Solid | Catalyst/Porous | Mixture | Custom`), Volltextsuche, Badges (`Built-in` read-only vs. `Custom`), Aktionen `+ New`, `Clone to Custom`, `Delete`, `Import Cantera/Chemkin/CSV` sowie eine **Kompatibilitäts-Ampel** gegen die aktuell aktiven Physik-Module (*„Fehlt für aktive Module: `emissivity`, `lj_sigma`“*).
   * **Tab 2 (`Property Toolbox`):** Datengetrieben aus `materials.catalog_schema` gruppiert (Mechanik in voller Ansys-Tiefe: Linear/Hyperelastisch, Plastizität, Kriechen, Lebensdauer, Festigkeit/Tsai-Wu/Puck, Viskoelastisch/Prony, CZM/Bruch, Geomechanik, SMA, Verbund; sowie gleich tiefe Fluid-/Multiphysik-Gruppen: EOS/Realgas, Rheologie/Viskoelastisches Fluid, Transport/LJ, Phasenwechsel/Kavitation, Strahlung/Fresnel, Katalyse/Monolith/CVI, Poroakustik JCA, EM/$B(H)$/Piezo, Batterie HPPC/Thermal Abuse). Klick auf `+` hängt genau das benötigte Modell an das Material an (kein Überladen mit 200 leeren Feldern!).
   * **Ehrliche Support-Badges pro Modell:** `Native C++20/GPU` (grün), `OpenFOAM` (amber), `Export/Spec` (neutral) — der Nutzer sieht sofort, was lokal gerechnet vs. nur exportiert wird.
2. **Zentrale/Rechte Spalte — 4-Modi-Eigenschaftseditor + Live-Kurven-Plotter (`egui_plot`):**
   * **4 umschaltbare Eingabemodi pro Eigenschaft:**
     1. **`Konstant`:** Einzelner SI-Wert (mit `DisplayUnitPrefs`-Umrechnung `K ↔ °C`, `Pa ↔ bar`, `mm ↔ m` bei strikt interner SI-Speicherung).
     2. **`Tabellarisch`:** Editierbare 1D/2D-Tabelle inkl. **Clipboard Copy-Paste aus Excel/CSV**, Wahl von `Linear / Akima / PCHIP / Log` und automatischer Monotonie-/Duplikat-Prüfung.
     3. **`Gleichung / Expression`:** Entweder typisiertes Gesetz-Formular (`Sutherland`, `NASA-7`, `Peng-Robinson`, `Carreau-Yasuda`, `Ogden`, `Johnson-Cook`, `Prony`, `JCA`, …) oder freie 7D-SI-Expression mit Live-Dimensionsprüfung.
     4. **`Experiment → Auto-Fit`:** Import/Paste von Versuchsdaten (Zug/Biaxial/Schub, Rheometer, DMA, DSC, $B(H)$, HPPC) + Klick auf **`Auto-Fit`** (`materials.fit`) → zeigt Rohmesspunkte (Scatter) + gefittete Kurve (Linie) + $R^2$, RMSE und Stabilitäts-Check (z. B. Drucker-Stabilität) direkt im `egui_plot`.
   * **Live-Evaluator-Plot (`materials.evaluate`):** Stellt $c_p(T)$, $\rho(T,p)$, $\mu(T,\dot{\gamma})$, $k(T)$, $\text{Pr}(T)$, $\sigma(\varepsilon)$ oder $\alpha(f)$ über frei wählbarem $[T_{\min}, T_{\max}]$- und Druck-Bereich dar — inkl. gestrichelter Markierung von $T_{\text{mid}}$ / $T_{\text{sol}}$ / $T_{\text{liq}}$, Hover-Fadenkreuz und Physik-Warnbanner bei negativen Werten, Unstetigkeiten oder nicht-SPD-Tensoren.
3. **Zweiter Studio-Reiter — „Stoffeigenschaften simulieren“ (`Virtual Test Lab & RVE`):**
   * **0D-Prüfbank (`materials.simulate_0d`):** Interaktive Slider für Temperatur $T$, Dehnrate $\dot{\varepsilon}$, Scherrate $\dot{\gamma}$, Druck $p$ oder Absorberdicke $d$ mit Live-Kurvenvergleich (z. B. Johnson-Cook bei 300 K vs. 800 K, Peng-Robinson vs. Ideal Gas, JCA-Impedanzrohr $\alpha(f)$, 0D-Batterie-Thermal-Runaway).
   * **3D-RVE-Homogenisierung (`materials.simulate_rve`):** Eingabe von Matrix + Faser/Pore + Volumenanteil $\phi$, Porosität $\varepsilon$, Faserwinkel/Lagenaufbau → zeigt sofort die analytische Schnellvorschau (Halpin-Tsai/Mori-Tanaka/Kozeny-Carman), bietet optional einen Button **„Exaktes 3D-RVE rechnen“** (asynchroner Job mit Fortschritt über unseren C++20-Solver) und einen 1-Klick-Button **„Ergebnis ins Material übernehmen“** (schreibt $\mathbf{K}_{\text{eff}}$, $\mathbf{C}_{\text{eff}}$, Darcy $\mathbf{K}$ direkt als Materialeigenschaft mit Quelle `[Simulated RVE]`).

### 8.2 Hover-Erklärungen (Kurztext + Live-Animation / `.webp`/`.gif` — **FREIGEGEBEN & AUDITIERT 2026-12-29**)
* **Verbindliche Spickzettel-Grundlage ([`INDEX.md` §7n & Snippet 55](resources/reference_spickzettel/INDEX.md)):**
  * **Basis (`9,1/10`, live `8/8` `--release` auf `egui 0.31.1`, `9,6–18,8 µs/Frame`):** [`Hover1Opus56`](resources/reference_spickzettel/LMArena/Frontend/Hover1Opus56/rust/hover_explainer/src/state.rs) — **nackter `Order::Tooltip`-Layer-Painter** (kein `egui::Area`, vermeidet `fade_in`- und `sizing_pass`-Repaints!), **0 Hz Idle-Repaint**, `220 ms` Debounce, `27,8 FPS` Cap mit `0.5 * predicted_dt`-Kompensation, sofortiges Schließen & VRAM-Eviction bei `!focused`/`any_down()`/Hover-Exit sowie **In-Place Single-Slot-Streaming** (`Arc::make_mut` + `TextureHandle::set_partial([0,0], ...)` — 0 `wgpu::Texture`-Neuanlagen, max. 1 Textur `≤ 256×128`).
  * **Cherry-Picks aus [`Hover2Opus55max`](resources/reference_spickzettel/LMArena/Frontend/Hover2Opus55max/rust/material_explainer/src/explainer/mod.rs) (`8,1/10`):** `WARM = 0.300 s` Warm-Hand-off über Zeilenlücken, asymmetrischer Cursor-Abstand (`+16,+18` / `-8`) + `4 px`-Rand auf `960×600`, die 3 stärkeren Szenen (`ViscoelasticProny` SLS, `ThermalRunawayLightOff` 4-Stufen, `AnisotropicRve` Flux-Triade) + `ShearThinningRheo`-Tracer und WCAG-Kontrast-Unit-Test. (**Ausschluss:** `Hover1Haiku55low` — kompiliert nicht auf `egui 0.31.1`.)
  * **Pflicht-Integration für `cockpit_rs`:** 8 `Arc<Galley>`s cachen (0 `String`-Allocs/Frame), mattes CAE-Chrome (`CornerRadius::same(2)`, `Shadow::NONE`), `ThemeTokens`-Mapping über `ok_col`/`warn_col`/`info_col` (nicht `primary_cta #004AFD`), Tastatur-Fokus (`has_focus()`), Click-to-Pin & `Esc`-Intercept **vor** `material_editor_modal.rs#L42`.

### 8.3 Modulaufteilung im Rust-Crate (`< 800` Zeilen je Datei)
* `src/ui/hover_explainer/{mod.rs, scenes.rs, stream.rs, catalog.rs}` — Ressourcensparendes Hover-System (sofort wiederverwendbar in Material Studio, Material Editor, Physics-Modellen & Solver-Settings; inkl. der 5 Pflicht-Unit-Tests aus `Hover1Opus56` + WCAG-Test).
* `src/state/material_studio.rs` — Schema-v2-DTOs (`PropertySource`, `MaterialSpecV2`, `FitResult`, `SimLabState`), Dirty-Flag & Validierung.
* `src/ui/material_studio.rs` — Haupt-Split-Fenster (Browser, Toolbox, Kompatibilitäts-Leiste, Modal-Scrim & Scroll-Container).
* `src/ui/material_property_editor.rs` — 4-Modi-Editor (Konstant, Tabelle + CSV-Paste, Gleichung, Experiment-Fit) + `egui_plot`-Live-Kurve.
* `src/ui/material_sim_lab.rs` — Reiter „Stoffeigenschaften simulieren“ (0D-Prüfbank & 3D-RVE-Homogenisierer + 1-Klick-Übernahme).
* `src/ipc/protocol_ops.rs` & `src/app_backend.rs` — Typisierte RPCs für `materials.{list,get,upsert,clone,delete,evaluate,fit,simulate_0d,simulate_rve,import_file,catalog_schema}` + Sync in `state.materials` (für `Node Inspector`, `Cell Zones` und `CaseGenerator`).

---

## 9. Meilenstein M14 — Verbindliche Spezifikation: Hybrid-CAE-Navigation & Ansys-Einstelltiefe (**UMGESETZT & VERIFIZIERT — Stand: 2026-12-29**)

> **Architektur-Entscheidung (Nutzer-Freigabe 2026-12-29):**  
> Nach dem Direktvergleich der M11-Screenshots (`m11_01`–`m11_07`) gegen **Ansys Fluent (`Outline View`)**, **Ansys Mechanical (`Details of ...`)** und alle 16 Referenzdialoge unter [`frontend/design_reference/assets/AnsysOptions/`](frontend/design_reference/assets/AnsysOptions/) trennen wir die beiden Arbeitswelten strikt nach ihrer Stärke:
> 1. **Normale Simulation (`Setup` · `Solve` · `Post` · `Compare`):** Fester, filterbarer **Hierarchischer `Outline Tree`** links + **angedockte, dichte `Details / Task Page`** (blockiert nie den 3D-Viewport beim Patch-Picking!).
> 2. **Parametrisierung & Optimierung (`Param & Opt`):** Unser bestehender **farbcodierter nTop-Block-Stack (`block_stack.rs`)** + **bidirektionaler Node-Graph (`node_graph.rs`)** + **Design-Points / DOE / TopOpt-Adjoint**.
> 3. **Bestehende Stärken bleiben 100 % erhalten:** Vulkan/`wgpu`-Viewport, Reverse-Z, ViewCube, Unlit-Oklab-LUTs, Section Cuts, CAD-Splines, A/B-Compare, Pie-Menu, `T1`–`T6` Matte Themes, 0 % Idle-GPU und alle `backend/ipc`-Verträge.

### 9.1 Neue Top-Bar-Workspaces (`WorkspaceTab` in `src/state/mod.rs`)
Statt der 6 teils inkonsistenten Tabs (`CAD & Domain | Meshing | Physics | Solve | Post | Compare`, bei denen in `Solve` das linke Panel verschwindet und in `Meshing` Physik-Blöcke angezeigt werden) gibt es **5 klar getrennte Workspaces** (`Alt+1..5`; alte CLI-/TOML-Namen `CadDomain`/`Meshing`/`Physics` mappen rückwärtskompatibel auf `Setup`):

| Workspace (`Alt+1..5`) | Linke Zone | Zweite Zone / Details | 3D-Viewport & Bottom-Drawer |
| :--- | :--- | :--- | :--- |
| **`1. Setup`** *(Standard beim Start: Geometry, Mesh, Models, Materials, Cell Zones, BCs, Solution-Vorbereitung)* | **Fester `Outline Tree`** (`255 px`, Suchfilter oben) | **Angedockte `Details / Task Page`** (`Stacked` unter dem Baum bei `< 1400 px`, `Side-by-Side` `320 px` rechts neben dem Baum bei `>= 1400 px`; manuell umschaltbar + einklappbar) | Voller 3D-Viewport + **kompakter 30-px-Kontext-Ribbon** (`Import CAD · Mesh · Models ▾ · Material Studio · Init · Validate · Generate`) + optionaler `BC/Mesh`-Schnell-Status |
| **`2. Solve`** *(Rechnen & Überwachen)* | **Exakt derselbe `Outline Tree`** (fokussiert auf `Solution`-Ast: `Methods`, `Controls`, `Report Definitions`, `Monitors`, `Init`, `Run`) | Angedockte `Task Page` für den gewählten `Solution`-Knoten (`Run Calculation` als Default) + rechts eingeklappbare `Mesh Metrics` | 3D-Viewport (Live-SHM / Defektzellen-Callout) + **Bottom-Drawer**: Live-Residuen + Live-Report-Monitor-Plots + Telemetrie |
| **`3. Post`** *(Auswertung)* | Kompakter `Results`-Baum / bestehende Viz-Karten (`Surfaces`, `Graphics`, `Plots`, `Reports`) | — (maximale 3D-Fläche!) | Unverändert unser starker M9–M12 Post-Viewport + Bottom-Spline-/Engineering-Drawer |
| **`4. Compare`** *(A/B & Pareto)* | — (Zen-Inspect-Default) | — | Unverändert unser starker A/B Wipe/Split + LIC + KPI-Delta + Pareto-Workspace |
| **`5. Param & Opt`** *(Parametrisierung, DOE & TopOpt/Adjoint)* | **Bestehender nTop-`block_stack.rs`** (fokussiert auf Parameter-Inputs `[P]`, Kopplungs-Pipeline, Ziele/Nebenbedingungen & Optimierer) | **`node_inspector.rs`** rechts unten | **Bidirektionaler `node_graph.rs`** (Workflow-/Optimierungs-DAG) + **Design-Points-Tabelle (`DP0..DPn`)** mit 1-Klick `Send to Compare A/B` + Live-Pareto |

### 9.2 Fester Hierarchischer `Outline Tree` (`src/ui/simulation_tree.rs`, `< 650` Zeilen)
Orientiert am realen Ansys-Fluent-`Outline View` & Mechanical-Baum, vollständig `current_tokens`-themed (`T1`–`T6`), mit **`Filter Text`-Suchfeld** oben (live Filterung inkl. Auto-Expand der Treffer, `Esc` löscht Filter) und präzisen Ein-Zeilen-Statusmarkern (`(On)` in `ok_col`, `(Off)` in `text_muted`, `(Warn)` in `warn_col`, `(Invalid)` in `err_col`, `[P]`-Badge für parametrisierte Felder):

```text
[ Filter tree... (Ctrl+F) ]                              [Stack|Side] [Collapse]
▾ Geometry & Domain
    ▸ Bodies & Regions (Turbine_Blade_Rev1 · Solid/Fluid)     [Watertight OK]
    ▸ Named Selections & Spatial Rules (4)                    [0 Overlaps]
    ▸ Coordinate Systems & Reference Frames (Global, MRF_01)
▾ Mesh
    Global Sizing & HexCore                                   [rev 0 · 15mm]
    Boundary Layer Inflation                                  [5L · y+=0.90]
    Refinement Zones (0)
    Mesh Quality & CheckMesh                                  [Skew 4.21 !]
▾ Setup
    General                                                   [Steady · C++20/GPU]
    ▾ Models
        Multiphase                                            (Off)
        Energy                                                (On · sensibleEnthalpy)
        Viscous                                               (On · k-ω SST)
        Radiation                                             (On · fvDOM S8)
        Heat Exchanger / Porous                               (Off)
        Species & Chemistry                                   (On · Arrhenius)
        Discrete Phase (DPM)                                  (Off)
        Solidification & Melting                              (Off)
        Acoustics                                             (Off)
        Structure / FSI                                       (Off)
        Eulerian Wall Film (EWF)                              (Off)
        Potential / Electrochemistry                          (Off)
        Battery Model                                         (Off)
        ▸ Specialized (MHD · VBM · Fiber · Icing/Ablation · ROM)
    ▾ Materials                                               [Open Studio...]
        ▸ Fluid (Air, Water, ...)
        ▸ Solid (Inconel_718, Steel_1.4301, ...)
        ▸ Mixture (...)
    ▾ Cell Zone Conditions
        ▸ Fluid (fluid_domain · Air · MRF Off · Porous Off)
        ▸ Solid (solid_blade · Inconel_718 · Source Off)
    ▾ Boundary Conditions
        ▸ Inlet (Leading_Edge_Inlet · velocity-inlet)
        ▸ Outlet (Trailing_Edge_Outlet · pressure-outlet)
        ▸ Wall (Blade_Wall · CHT coupled, Root_Wall · adiabatic)
        ▸ Internal / Interfaces / Cyclic / Symmetry
    Mesh Interfaces (CHT mappedWall, AMI)
    Dynamic / Moving Mesh                                     (Off)
    Operating & Reference Values                              [101325 Pa · 300 K]
    Named Expressions (SI-checked)                            (0)
▾ Solution
    Methods                                                   [Coupled 5x5 · 2nd]
    Controls                                                  [CPR-AMG · GPU Auto]
    ▾ Report Definitions                                      (3 valid)
        report-cd (Force · Blade_Wall)                        [Valid]
        report-mass-balance (Flux)                            [Valid]
        report-tmax (Volume Max · T)                          [Valid]
    ▾ Monitors
        Residuals                                             [1e-6]
        Report Files & Report Plots
        Convergence Conditions                                (Off)
    Cell Registers                                            (0)
    Initialization & Patching                                 [Hybrid]
    Calculation Activities                                    [Autosave: 50]
    Run Calculation                                           [500 iters]
▾ Results
    ▸ Surfaces (Section Planes P1..P3, Iso-Surfaces, Wall Splines)
    ▸ Graphics (Contours, Vectors, Streamlines, Volume, LIC)
    ▸ Plots (Wall Gradient, Cp/u+, XY, Mesh Histograms)
    ▸ Reports & Integrals (Surface/Volume/Forces/Heat)
```

* **Bidirektionale 3D-Selektion:**
  * Klick auf einen Patch unter `Boundary Conditions` oder `Named Selections` hebt diesen sofort im 3D-Viewport (`primary_cta`) hervor und öffnet seine Per-Patch-Task-Page.
  * Klick auf eine Fläche im 3D-Viewport (GPU `R32Uint`-Pick) selektiert und scrollt automatisch zum passenden Eintrag unter `Boundary Conditions` im `Outline Tree`!
  * Rechtsklick auf jeden Baumknoten bietet kontextsensitive Aktionen (`Enable/Disable`, `Duplicate`, `Delete`, `Isolate in 3D`, `Hide/Show`, `Reset to Defaults`, `Promote to Parameter [P]`).

### 9.3 Angedockte `Details / Task Page` & Kompakte 2-Spalten-Modelldialoge (`AnsysOptions`-Dichte)
Ersetzt die bisherigen großen, halbleeren Modals (`m11_02_t1_physics_modal.png`) im Alltags-Workflow:

1. **Standard-Verhalten (`src/ui/task_page.rs`):**
   * Klick auf **jeden** Knoten im `Outline Tree` zeigt dessen Einstellungen **sofort angedockt** — der 3D-Viewport bleibt bedienbar (Orbit, Zoom, Patch-Picking).
   * Einheitliche Fußleiste in der Task Page: `Apply` (mit Dirty-Punkt), `Revert`, `Reset Defaults` sowie optionaler **`Expand ↗`**-Button für komplexe 2-Spalten-/Multi-Tab-Modelle.
   * **Direkte `HoverExplainerState`-Integration (§8.2):** Hovern über Modell-Optionen, Konstanten (`a1`, `Beta_i`, `Mushy Zone Constant`, `Prt`, `C_mu`, `R_contact`) zeigt sofort den 0-Hz-Idle-Rich-Tooltip.
   * **Direkte `[P]`-Parametrisierung:** Neben jeder numerischen Eingabe existiert ein dezenter 14-px-`[P]`-Toggle — aktivierte Felder erscheinen automatisch als Eingabeparameter im **`Param & Opt`**-Workspace!
2. **Pflicht-Tiefe der neuen Task Pages (1:1 gegen [`AnsysOptions/`](frontend/design_reference/assets/AnsysOptions/) & Backend):**
   * **`Per-Patch Boundary Conditions` (`src/ui/task_page_bc.rs`):** Eigene Sub-Tabs je nach Patch-Typ & aktiven Modulen:
     - `Momentum` (`velocity-inlet`: Magnitude/Normal/Components/Mass-Flow; `pressure-outlet`: Gauge Pressure, Backflow; `wall`: No-Slip/Moving/Rotating/Roughness `Ks, Cs` + Spatial-Rule-DSL-Bindung),
     - `Turbulence` (Specification Method: `Intensity & Length Scale` / `Intensity & Hydraulic Diameter` / `k & omega`),
     - `Thermal` (alle 7 Ansys-Wandmodi inkl. `Heat Flux`, `Temperature`, `Convection`, `Radiation`, `Mixed`, `Coupled (CHT)`, `System Coupling` + `Shell Conduction` + `R_contact` — strikt **pro Patch**, kein globaler Broadcast mehr!),
     - `Radiation` (Internal Emissivity, Diffuse Fraction, BC-Typ), `Species` (Massen-/Molenbrüche je Spezies), `Multiphase` (`alpha` je Phase), `DPM` (`reflect/trap/escape`).
   * **`Cell Zone Conditions` (`src/ui/task_page_zones.rs`):** Pro Region (`Fluid`/`Solid`): Material-Dropdown (aus Material Studio), `Frame Motion (MRF)` (RPM, Achse, Ursprung + Live-3D-Gizmo), `Porous Zone` (Darcy `D` & Forchheimer `F` Hauptachsen), `Source Terms` (Masse/Impuls/Energie/Spezies), `Fixed Values`, `Battery Active Zone Role` (Tab/Cell/Busbar).
   * **`Models` — Dichte 2-Spalten-Layouts exakt nach [`AnsysOptions/`](frontend/design_reference/assets/AnsysOptions/):**
     - `Viscous` ([`005336.png`](frontend/design_reference/assets/AnsysOptions/Screenshot%202026-12-20%20005336.png)): Links `Model` (11 Radio-Optionen), `k-omega Model` (`Standard/GEKO/BSL/SST/WJ-BSL-EARSM`), `Near-Wall Treatment`, `Options` (`Viscous Work`, `Curvature`, `Corner Flow`, `Kato-Launder`, `Prod. Limiter`), `Transition`; Rechts **direkt sichtbar** alle 13 `Model Constants` ohne Tab-Wechsel!
     - `Multiphase` ([`005408.png`](frontend/design_reference/assets/AnsysOptions/Screenshot%202026-12-20%20005408.png)): 4 kompakte Tabs (`Models | Phases | Phase Interaction | Population Balance`) inkl. `Coupled Level Set + VOF`, `Open Channel`, `Implicit Body Force`, `Explicit/Implicit`, `Sharp/Dispersed`, `Interfacial Anti-Diffusion`.
     - `DPM` ([`005444.png`](frontend/design_reference/assets/AnsysOptions/Screenshot%202026-12-20%20005444.png), [`005449.png`](frontend/design_reference/assets/AnsysOptions/Screenshot%202026-12-20%20005449.png)): 5 Tabs (`Tracking | Physical Models [alle 10 Force/Collision/Boiling/Erosion-Flags] | UDF | Numerics | Parallel`) + `Injections...`.
     - `Battery` ([`005601.png`](frontend/design_reference/assets/AnsysOptions/Screenshot%202026-12-20%20005601.png)): 6 Tabs (`Model Options | Conductive Zones | Electric Contacts | Model Parameters | UDF | Advanced`), `CHT/MSMD`, `NTGK/ECM/Newman P2D`, `Cluster Cells (Nx,Ny,Nz)`, `C-Rate/Current/Voltage/Power/Resistance` & Stop-Kriterien.
     - `Radiation` ([`005249.png`](frontend/design_reference/assets/AnsysOptions/Screenshot%202026-12-20%20005249.png)), `HEX` ([`005301.png`](frontend/design_reference/assets/AnsysOptions/Screenshot%202026-12-20%20005301.png)), `Species` ([`005421.png`](frontend/design_reference/assets/AnsysOptions/Screenshot%202026-12-20%20005421.png)), `Structural` ([`005505.png`](frontend/design_reference/assets/AnsysOptions/Screenshot%202026-12-20%20005505.png)), `Acoustics` ([`005515.png`](frontend/design_reference/assets/AnsysOptions/Screenshot%202026-12-20%20005515.png)), `EWF` ([`005525.png`](frontend/design_reference/assets/AnsysOptions/Screenshot%202026-12-20%20005525.png)), `Potential/Electrochem` ([`005535.png`](frontend/design_reference/assets/AnsysOptions/Screenshot%202026-12-20%20005535.png)), `Solidification & Melting` ([`005546.png`](frontend/design_reference/assets/AnsysOptions/Screenshot%202026-12-20%20005546.png)), `VBM` ([`005633.png`](frontend/design_reference/assets/AnsysOptions/Screenshot%202026-12-20%20005633.png)), `Fiber` ([`005702.png`](frontend/design_reference/assets/AnsysOptions/Screenshot%202026-12-20%20005702.png)) — alle mit ehrlichen `SUPPORTED` / `PLANNED` / `EXPORT`-Badges aus `feature_support_matrix`.
   * **`Solution` Task Pages (`src/ui/task_page_solution.rs`):**
     - `Methods`: `Coupled 4x4/5x5 JFNK` / `SIMPLE` / `SIMPLEC` / `PISO` / `PIMPLE`; `Gradient (WLS/Green-Gauss)`, `Momentum/Energy/Turbulence Schemes`, `Transient (Steady / BDF1 / BDF2 / Harmonic Balance N_H)`, `Non-Ortho Correctors`.
     - `Controls`: URFs (`p, u, T, k, omega, rho`), `Pseudo-Time CFL`, `Linear Solver (Two-Stage CPR / buoyantLSC / FP32-AMG / BiCGStab)`, `Hardware Backend` (`Auto / CPU OpenMP / CUDA FP32-AMG / CUDA FP64` direkt aus `physics.capabilities`!).
     - `Report Definitions & Monitors`: CRUD-Tabelle (`Add Force / Surface Integral / Volume Integral / Mass Flux`), Zuordnung zu Patches/Zonen, Plot-/File-Toggle, `Convergence Conditions` (Auto-Stop wenn `std(Cd) < 1e-4` über letzte `N` Iterationen).
     - `Initialization & Patching`: `Hybrid` / `Standard` (Compute from Patch) / `Warm-Start (.ip)` + Regionen-Patch-Regeln (`Cell Register -> Field = Value`).
     - `Calculation Activities` & `Run Calculation`: Autosave-Intervall, `.set`/`.ip`-Export, Iterations-/Zeitschritt-Steuerung, `Start / Resume / Write Now / Stop / Abort`.

### 9.4 Dedizierter `Param & Opt`-Workspace (`src/ui/param_opt_workspace.rs`, `< 650` Zeilen)
* **Vollständige Zweitverwertung von `block_stack.rs`, `node_graph.rs` & `node_inspector.rs`:**
  * Links (`block_stack.rs` im Param-Modus): Alle mit `[P]` markierten Parameter aus dem `Outline Tree` (`Input Parameters`), gekoppelte Pipeline-Blöcke, Zielfunktionen (`Objectives`), Nebenbedingungen (`Constraints`) & Optimierer-Block (`Brinkman 5×5 TopOpt + GCMMA`, `NURBS Shape Adjoint`, `DOE / Latin Hypercube`).
  * Mitte/Oben: Bidirektionaler `node_graph.rs` (zeigt Datenfluss `Params → CAD/Morph → Mesh → Coupled Solve → Reports → Adjoint/Optimizer`).
  * Mitte/Unten: **Design-Points-Tabelle (`DP0..DPn`)** mit editierbaren Parameterwerten, `Run Selected / Run All`, Output-KPIs (`Cd`, `Δp0`, `T_max`, `Mass`) und **1-Klick `Send to Compare A / B`**!
  * Rechts unten: `node_inspector.rs` + Live-Pareto-Mini-Chart.

### 9.5 Modulaufteilung & State-Erweiterungen (`< 800` Zeilen je Datei)
| Neue / geänderte Datei in `frontend/cockpit_rs/src/` | Verantwortung |
| :--- | :--- |
| `state/setup_tree.rs` *(neu, ~450 Z.)* | `TreeNodeId`, `TaskPageDockMode` (`Stacked`/`SideBySide`), `PatchBcConfig`, `CellZoneConfig`, `ReportDefinitionEntry`, `InitConfig`, `ParamBinding` (`[P]`), `DesignPointRow` |
| `ui/simulation_tree.rs` *(neu, ~600 Z.)* | Persistenter `Outline Tree` inkl. `Filter Text`, Status-Badges, Rechtsklick-Menü & bidirektionalem 3D-Patch-Sync |
| `ui/task_page.rs` *(neu, ~550 Z.)* | Docked `Details / Task Page`-Host (`Stacked` / `Side-by-Side`), `Apply/Revert/Reset/Expand`, `[P]`-Toggles, `HoverExplainerState`-Wiring & dichte 2-Spalten-Modelldialoge (ersetzt halbleere Modals; `module_config_modal.rs` wird zum optionalen `Expand ↗`-Dialog verdichtet) |
| `ui/task_page_bc.rs` *(neu, ~500 Z.)* | Per-Patch-BC-Editor (`Momentum/Turbulence/Thermal/Radiation/Species/Multiphase/DPM`) & `Cell Zone Conditions` |
| `ui/task_page_solution.rs` *(neu, ~480 Z.)* | `Methods`, `Controls` (`physics.capabilities` GPU/CPR), `Report Definitions`, `Monitors`, `Initialization & Patching`, `Calculation Activities`, `Run Calculation` |
| `ui/param_opt_workspace.rs` *(neu, ~450 Z.)* | `Param & Opt`-Tab mit umgewidmetem `block_stack.rs`, `node_graph.rs`, `node_inspector.rs` & Design-Points-Tabelle |
| `io/project.rs` *(Update auf `project.toml` v5)* | Rückwärtskompatible (v1–v4 lesbar!) Persistenz für `patch_bcs`, `cell_zones`, `report_definitions`, `initialization`, `param_bindings` & `design_points` |

### 9.6 Abnahmekriterien M14 (Definition of Done)
1. [x] **Kein Verlust bestehender Features:** `102/102` Unit-Tests (`101` Debug in `0,06 s` + Release-Hover-Benchmark `procedural_frame_under_150us` in `0,11 s`, `0` Compiler-Warnungen). Live-E2E `backend_ipc_parity`: `3/5` grün (`hello/schema/cfdgeo01`, `BladeRev1CFD.prt`, `mesh/case/results`); `2/5` (`v031`, `v032`) scheitern weiterhin im unberührten parallelen Backend-WIP (`cfd_solver_native status=-20: FaceClass::invalid`).
2. [x] **Muskelgedächtnis & Dichte:** `Outline Tree` bleibt in `Setup` und `Solve` links verankert (`Filter tree... (Ctrl+F)` inkl. Auto-Expand); `Model: Viscous` zeigt Modell/Optionen links und alle 13 SST-Konstanten inkl. `[P]`-Pins rechts ohne Tab-Wechsel (`m14_p2_01_setup_viscous_dark.png`).
3. [x] **3D <-> Baum-Synchronität:** `select_patch(Some(pid))` synchronisiert im `Setup`-Tab automatisch `TreeNodeId::PatchBc(pid)` inkl. Scroll-in-View und öffnet die Per-Patch-BC-Task-Page (`m14_p2_02_setup_bc_t1.png`).
4. [x] **Param & Opt Durchgängigkeit:** `[P]`-Bindings aus Baum/Task-Pages fließen in `state.setup_tree.param_bindings` und in die Design-Points-Tabelle (`DP0..DPn` + `-> A`/`-> B` + Live-Pareto) neben `block_stack.rs` und `node_graph.rs` (`m14_p2_09_param_opt_dark.png`); verlustfreie `project.toml`-v5-Persistenz inkl. `(module, key, val)`-Tupel-Fix und Paket-3.G-Payload-Buildern (`cell_zones`, `initialization`, `report_definitions`).
5. [x] **Material Studio (§8) & Hover Explainer (§8.2):** 44 Katalogeinträge, 10 prozedurale Szenen (inkl. 4 Cherry-Picks aus `Hover2Opus55max`), nackter `Order::Tooltip`-Painter, 8 gecachte Galleys, 0 Hz Idle, WCAG-Tests über `T1`–`T6`, `Library`/`Toolbox`, 4-Modi-Editor + `Auto-Fit`, 0D-Testbank (Peng-Robinson vs. Ideal Gas) & 3D-RVE-Homogenisierung (`Halpin-Tsai`, `Kozeny-Carman`). *Hinweis:* Backend-RPCs aus `SUGGESTIONS_BACKEND.md` §19 (exakter 3D-RVE-Job, `catalog_schema`, `fit`, `import_file`) stehen noch aus und laufen aktuell ehrlich über lokale Vorschau/OLS-Rechner bzw. `materials.upsert`.
6. [x] **Hygiene & Responsive Audit:** Jede `.rs`-Datei unter `frontend/cockpit_rs/src/` strikt `< 800` Zeilen (Max: `app.rs` = 794, `io/binary_buffers.rs` = 793, `app_backend.rs` = 769, `io/project.rs` = 767); `0` Compiler-Warnungen; `0 %` Idle-GPU; 10 Workflow-Screenshots (`m14_p2_01..10`) über `1600×960` (`Side-by-Side`), `960×600` (`Stacked`), `T1` Light & `T3` Dark in Pass 2 visuell bestanden.




