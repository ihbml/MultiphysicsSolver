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

#### **M4 — `Compare`, SI-Field-Calculator, Surface-LIC, Optimierungs-DAG & Persistenz (Weitgehend abgeschlossen)**
* [x] **7-Exponenten SI-Field-Calculator (Pure-Rust AST):** Parser prüft Dimensionen vorab (`p + 0.5 * dot(U, U)`-Guard mit Korrekturhinweis) und lädt gültige abgeleitete Felder direkt als GPU-Buffer in den Viewport (`src/calc/si_units.rs`, `si_eval.rs`; externe Rhai-Skripting-Konsole optional nachrüstbar).
* [x] **`Compare`-Workspace & Zen-Inspect (`Shift+Space`):** Automatischer Zen-Modus (inkl. `Panels`-Rückkehrbutton), interaktiver A/B-Wipe-Viewport, GPU-Differenz-Shader ($\Delta\phi = \phi_B - \phi_A$ auf strikt bei `0` zentrierter Moreland-LUT), 11-Tap-Surface-LIC, KPI-Deltas ($\Delta C_d$, $\Delta p_0$, $\Delta T_{\max}$, $\eta$), 6-Sektor Radial-Pie-Menu & monoton sortiertes Pareto-Front-Mini-Chart (`src/state/compare_state.rs`, `src/ui/compare_hud.rs`).
* [ ] **Optimierungs-DAG-Erweiterung (Phase-4-Vorbereitung):** Frontend-`Opt Loop`-Node-Stub im Graph vorhanden; NURBS/SIMP-Morphing, Zielfunktionen, Nebenbedingungen und Adjoint-/MMA-Schleifen folgen gekoppelt ans Backend in Phase 4.
* [x] **Git-freundliche Projekt-Persistenz:** Deterministischer Serializer/Parser für deklarativen Projekt-Intent (`project.toml` in `src/io/project.rs` + `File -> Save project.toml...`); ableitbarer Binär-Cache (`.mphys`) bleibt getrennt.
* [x] **M4 Visual-Polish & Z-Fighting-Fix:** Skaleninvarianter Reverse-Z-Pull für Edges/Gizmos, Grid-Tiefe ohne Depth-Write + Root-Offset, stumpfe Endkante an der Demo-Schaufel, gefüllte Oklab-Schnittebene mit Amber-Rahmen, baryzentrisches Zell-Wireframe im `Solve`-Tab, geglättete Skewness-Verteilung, getrennte `Flow In`/`Heat Flux`-Pfeile, nummerierter `Simulation Setup`-Block-Stack mit sichtbaren Slider-Tracks & umbrochener DSL-Vorschau.
* **Abnahme M4:** `25/25` Unit-Tests (inkl. SI-Calculator, A/B-Delta, Pareto-Monotonie & `project.toml`-Roundtrip) + Live-IPC-Paritätstest grün (`0` Warnungen); alle 5 Workspaces (`CAD`, `Physics`, `Solve`, `Post`, `Compare`) per Screenshot gegen `target_*.jpg` verifiziert.

