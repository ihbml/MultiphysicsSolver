# CFDSolver / MultiphysicsSolver Platform — Master Roadmap

> **Strategische Ausrichtung:** Aufbau eines **eigenständigen, hochskalierenden In-Memory Multiphysics-, Vernetzungs- und Optimierungs-Stacks** (**C++20 / CUDA** für Mesher, gekoppelte FVM- & SPH-FVM-Kerne, **Rust** für `.mphys`-Zero-Copy-I/O, SPMC-Streaming & `wgpu + egui`-Cockpit, **Python** für Orchestrierung, CAD-Pipeline & Plugin-Specs), bei dem OpenFOAM als mathematische Orientierung & Drop-in-Validierungsreferenz dient.  
> **Normative Dokumente:** **[`AGENTS.md`](AGENTS.md)** · **[`INVARIANTS.md`](INVARIANTS.md)** · **[`CONTRACTS.md`](CONTRACTS.md)** · **[`ARCHITECTURE.md`](ARCHITECTURE.md)** · **[`SUGGESTIONS_BACKEND.md`](SUGGESTIONS_BACKEND.md)** · **[`literature_survey_2026.md`](resources/papers/literature_survey_2026.md)** · **[`docs/BLUEPRINT_AND_AUDIT_SUMMARY.md`](docs/BLUEPRINT_AND_AUDIT_SUMMARY.md)**

---

## Phasen-Übersicht

```mermaid
flowchart LR
    P1["Phase 1: Fundament, CAD &<br/>Prototyp-Kern (Erledigt)"] --> P20["Phase 2.0: Architektur-Härtung,<br/>Pass-Pipeline & High-Scale Mesher<br/>(Sprints 1–3, Erledigt)"]
    P20 --> P25["Phase 2.5: Dual-Mode Coupled/PISO<br/>C++20/CUDA Solver & .mphys Streaming (AKTUELL)"]
    P25 --> P3["Phase 3: Multiphysik-Module 3A-3G (Erledigt) &<br/>Natives Rust wgpu/egui Cockpit (Offen)"]
    P3 --> P4["Phase 4: Hybrider Enzyme/NURBS-Adjoint,<br/>SIMP/FOSM TopOpt & ASME V&V 20"]
    P4 --> P5["Phase 5 (Future Horizon): MPI-Cluster<br/>(100M+ Zellen) & Quantum-Ready CFD"]
```

---

## Phase 1: Fundament, CAD-Ingestion & Literatur-/Spickzettel-Synthese (Abgeschlossen)

* [x] **WSL2 & OpenFOAM-Referenzbasis (`OpenFOAM_base/openfoam`):**
  * Lokale Referenzquellen für FVM-Operatoren, Randbedingungen und `checkMesh`-Kreuzvalidierung.
* [x] **CAD & Geometry Ingestion Engine (`backend/geometry/`):**
  * Unterstützung für ISO-10303 STEP (AP203/214/242 via Gmsh/OCCT & B-Rep-Parser), Binary/ASCII STL, Wavefront OBJ und Siemens NX `.prt`.
  * Vollständiger Oberflächen- & Topologie-Auditor (Wasserdichtheit, 2-Manifold, Euler-Charakteristik, Normalenorientierung) sowie Ganzdatei-Einheitenerkennung (`mm`, `cm`, `m`, `in`) mit `OCCTargetUnit`-Kopplung und Dreiecksbudget-Guard (`AUD-005`).
* [x] **Wissenschaftliches & Algorithmisches Fundament ([`literature_survey_2026.md`](resources/papers/literature_survey_2026.md) & [`INDEX.md`](resources/reference_spickzettel/INDEX.md)):**
  * Vollständige mathematische Auswertung von 23 Spezialkapiteln + struktur-erhaltenden Operatoren (*DiFVM*, *VoroCrust*, *Mosaic/PUMA*, *fTetWild*, *WSRD*, *Stromberg 23 Super-Elements*, *Mangani/Darwish $4\times 4$ MRF-Coupled*, *El Ouafa Two-Phase PCD*, *Klaij-Vuik Krylov/AL-SIMPLE*, *CPR*, *Yu/Müller STEP-NURBS-Adjoint*, *OPMIS SPH-FVM*, *Mimetischer Hodge-Stern* & *Port-Hamiltonsche Kopplung*) inkl. 30 kuratierter C++20/CUDA/Rust Gold-Snippets.
* [x] **Erster nativer C++20/OpenMP Octree-Hexcore & DiFVM-Prototyp (`backend/meshing/native/`):**
  * Grundlegende SoA-Topologie, Gauss-Schluss auf Maschinenpräzision ($\le 10^{-15}$), LDU-Ordnung, `MeshErrorMap`-Felder und `constant/polyMesh`-Export.

---

## Phase 2.0: Architektur-Härtung, Pass-Pipeline & High-Scale Mesher Blueprint (Sprints 1–3 — Fokus Jetzt)

*(Gemäß [`SUGGESTIONS_BACKEND.md` §16](SUGGESTIONS_BACKEND.md) und [`docs/BLUEPRINT_AND_AUDIT_SUMMARY.md`](docs/BLUEPRINT_AND_AUDIT_SUMMARY.md))*

### Sprint 1 — C-ABI-Vertrag, Agent-DX Guardrails & Kritische P0-Blocker
* [x] **Normatives Agent- & Verifikations-Kit:** [`AGENTS.md`](AGENTS.md), [`INVARIANTS.md`](INVARIANTS.md), [`CONTRACTS.md`](CONTRACTS.md), Suchfilter [`.ignore`](.ignore), Zeilenenden-/Binärregeln [`.gitattributes`](.gitattributes), unabhängiges FVM-Invarianten-Orakel + `mesh_fingerprint` ([`backend/meshing/invariants.py`](backend/meshing/invariants.py)) und Build/Verify-CLI ([`tools/dev.py`](tools/dev.py)).
* [x] **Single-Source C-ABI Schema & Laufzeit-Layout-Handshake (`Blueprint §3.1`, `AUD-037`):** [`abi/cfd_abi.toml`](abi/cfd_abi.toml) + [`tools/abi_gen.py`](tools/abi_gen.py) + `cfd_abi_layout_json()` / `cfd_mesher_last_error()` prüfen `abi_version`, `sizeof` und alle Feld-Offsets beim Laden der DLL.
* [x] **Kritische P0-Sofortfixes (`7/7` L0-Regressionstests grün in [`tests/test_sprint1_audit_and_invariants.py`](tests/test_sprint1_audit_and_invariants.py)):**
  * `AUD-001` & `AUD-032`: Use-after-move der Rand-Patchnamen behoben (`inlet`, `outlet`, `sides`, `top`, `bottom`, `wall` vollständig erhalten).
  * `AUD-003`: Eindeutiges `farfield_bbox`-Layout `[xmin, ymin, zmin, xmax, ymax, zmax]` ohne Rate-Heuristik.
  * `AUD-004`, `AUD-014` & `AUD-025`: CHT-Zonenverschachtelung und Zell-Regionszuordnung über **Generalized Winding Number** statt `cKDTree`; `coupledWall_solid` / `coupledWall_fluid` korrekt zugeordnet.
  * `AUD-005`, `AUD-007`, `AUD-008`, `AUD-015`, `AUD-039`: STEP-Einheiten > 64 kB + Gmsh-Dreiecksbudget, C-ABI Bounds-/NaN-Validierung gegen SEGV/OOB, expliziter `domain_mode`-Vorrang und OpenFOAM-kompatibles Binärformat (`arch` + `<N>\n(`).
* [x] **Test-Hygiene & Asset-Entkopplung (`AUD-026`, `Blueprint §3.2`):** Entfernen sämtlicher manueller `mesh.boundaries`-Überschreibungen in E2E-Tests, sauberes `pytest.skip` bei fehlenden externen Groß-Assets (`CFD_EXTERNAL_ASSETS`), CAD-Tessellierungs-Plattencache (`.cache/cad/*.npz`) und harte Zeit-/RAM-Budgets je Testebene (`L0`–`L4`).

### Sprint 2 — Pass-Zerlegung, $\mathcal{O}(h^2)$ Cut-Cell/Snapping & High-Scale-Fundament
* [x] **Bit-identische Monolith-Zerlegung von `octree_hexcore.cpp` + Python-Monolithen (`Sprint 2A` & `2C`, `Blueprint §2.1`):**
  * Aufteilen von `octree_hexcore.cpp` (2.432 Z.) in 9 Pass-Module (`backend/meshing/native/src/passes/*.cpp`, < 575 Z./Datei) sowie Zerlegung von `models.py`, `difvm_topology.py`, `mesh_engine.py` und `geometry_sdf.py` in `< 660`-Zeilen-Submodule mit Re-Export-Fassaden (`AGENTS.md` Regel 6).
* [x] **Wand-Snapping-Sanierung & QEF-Feature-Snap (`Sprint 2B` + `2C`, `AUD-002`, `Blueprint §1.2.3`):**
  * Strikte Vorzeichenaktivierung + simultanes Snapping mit gedämpfter lokaler Relaxation auf `wall_incident_cells` ($\mathcal{O}(n_{\text{wall}})$) + Polyeder-Promotion (Kugelflächenfehler `-1,1 %`, `100 %` gesnappt) + 3×3-Jacobi-QEF-Feature-Snap für scharfe Kanten/Ecken ($\theta > 35^\circ$).
* [x] **Speicher-, CSR- & Parallelisierungs-Umbau (`Sprint 2C`, `AUD-006`, `AUD-017`, `AUD-018`, `AUD-019`, `AUD-028`, `AUD-040`, `AUD-041`):**
  * `PatchId : uint8_t` (keine `std::string` je Fläche), flaches SoA/CSR-`FaceStore` & `cell_face_offsets`/`cell_face_ids`, parallele Sort+`lower_bound`-Vertex-Deduplizierung ohne `vmap`, sofortiges Freigeben transienter Puffer, `CSRSequence` im `UnstructuredMesh` ohne Python-Listen, Konvergenzcodes `-13`/`-14`, strikte Zyklus-Validierung (`AUD-028`) und kalibrierter RAM-Guard (`avail/1200`). *Gemessen auf `1,39M` Zellen (`5,98M` Flächen): **7,72 s** bei `OMP_NUM_THREADS=10`, **3,76×** End-to-End-Speedup (`1T -> 10T` auf 357k Zellen) und linear `~2,38 kB/Zelle` Peak-RSS-Delta (inkl. Python-SoA-Kopie; finaler Schritt auf $\le 600\text{ B/Zelle}$ folgt in Sprint 3 via 16-B Morton + `MeshHandle`).*
* [x] **Skalen-/Translationsinvarianz, Orientierung & OpenFOAM-Templates (`Sprint 2D`, `AUD-009`, `AUD-010`, `AUD-014`, `AUD-016`, `AUD-020`, `AUD-022`, `AUD-029`, `AUD-031`, `AUD-035`):**
  * Relative `h_min`/`h_max`-Skalierung (`1e-3..1e3 m`), automatische Normalisierung geschlossener/invertierter Schalen (`AUD-010`), `strict_native=True` als Standard (`AUD-016`), `split_regions` mit `mappedWall` (`nearestPatchFace`) + `export_multiregion_openfoam_case`, lauffähige `simpleFoam`/`chtMultiRegionFoam`-Templates (`CaseGenerator`, verifiziert via `FoamReader` & Strukturgates; lokale WSL2-Instanz ohne OpenFOAM-Binaries), lineare `STORE_VAR`/`LOAD_VAR`-`expression_engine` (`AUD-035`) und IPC-`geometry_id`-Prüfung (`AUD-020`). Verifiziert über [`test_sprint2_scale_and_hardening.py`](tests/test_sprint2_scale_and_hardening.py) (`L0 21 passed in 27.3s`, `L1 190 passed in 118.4s`).

### Sprint 3 — Konforme Strategie-C Grenzschicht, `FeatureGraph`, Linearer Morton-Octree & Plugin-System
* [x] **Skalenbewusster `FeatureGraph` & Weingarten-Krümmung (`Blueprint §1.2.1–1.2.2`, `AUD-033`):**
  * Gefensterter Normalensprung $\Theta_w(e)$ ($w = 2h_{\min}$), Canny-Hysterese, `smooth_patch`-Flood-Fill ([`feature_graph.py`](backend/meshing/feature_graph.py)), Cazals/Pouget Weingarten-Jet-Fit $\mathbf{W}=\mathbf{I}^{-1}\mathbf{II}$ innerhalb glatter Gebiete mit 20-B-CCBC-Export ([`weingarten.py`](backend/meshing/weingarten.py)) sowie `CurvatureMethod.WEINGARTEN` ([`_sdf_sizing.py`](backend/meshing/_sdf_sizing.py)).
* [x] **Konforme 3D-Grenzschicht nach Strategie C (`Blueprint §1.1`, `AUD-011`–`013`):**
  * `bl_prep_thickness_field` ($t_{\text{reach}}$, Lipschitz-geglättetes $\delta$), `solve_strand_growth_rates` mit `bl_scale`-Feld, `generate_conformal_bl_strategy_c` / `generate_offset_bl_mesh` ([`bl_strategy_c.py`](backend/meshing/bl_strategy_c.py)) mit **quadratischer Prismen-Jacobi-Schranke** (`compute_prism_jacobian_bound`, `Snippet 25`), konformem LDU-Stitching (`assert_fvm_invariants` bestanden) und Hinterkanten-Keilerkennung; dazu gekoppeltes **2D-`faMesh`** mit exakter Dreiecks-Abwicklungs-Geodäten ([`famesh_geodesic.py`](backend/meshing/famesh_geodesic.py)).
* [x] **Topologisches `ZoneDetect` mit Strahl-Blockierung & Baffles (`Blueprint §1.3`):**
  * Natives `cfd_sdf_segment_blocked` (`TriangleAABBTree::segment_intersects` in [`sdf_engine.cpp`](backend/meshing/native/src/sdf_engine.cpp)) + [`zone_detect.py`](backend/meshing/zone_detect.py) sperren Leckpfade durch dünne Wände ($< h_0$) zuverlässig und berechnen $R_{\text{th}} = \tau/\lambda$ inkl. optionalem `extract_cht_twin_faces`-Stitching.
* [x] **16-Byte Linearer Morton-Octree, `regular_faces`/`general_faces`-Split & Deklarative `ModuleSpec`-Plugins (`Blueprint §1.4.1–1.4.2`, `§2.2`, `AUD-021`, `AUD-036`, `AUD-038`):**
  * `Leaf` (`sizeof == 16`) & `RegularFace` (`sizeof == 12`) in [`linear_octree.hpp`](backend/meshing/native/include/linear_octree.hpp) / [`linear_octree.cpp`](backend/meshing/native/src/linear_octree.cpp) mit lock-freier 4096er-Suche & 8-Bit-Lattice-Besitzregel: **218,0 B/Zelle** bei **6,12M Zellen** (`13,37 s`, 10T) bzw. **110,7 B/Zelle** & **7,56× Speedup** (`1T -> 10T` auf 320k Zellen).
  * Zero-Copy `mmap` `MeshHandle` für 65.536er `.mphys`-Chunks ([`mesh_handle.py`](backend/native_rust/mesh_handle.py)), Subprocess-IPC-Isolation mit Hart-Cancel & RAM-Watchdog ([`async_jobs.py`](backend/ipc/async_jobs.py)) und generische `Registry[T]` (`cfdsolver.*`, `ModuleSpec`, `BoundaryConditionSpec`, `MaterialLaw`-`d_dT`-Parität in [`plugin_registry.py`](backend/physics_modules/plugin_registry.py)).
  * **WSL2 OpenFOAM v2606 Live-Gate (`openfoam2606` in `Ubuntu-26.04`):** `checkMesh`, `simpleFoam` (2 Iterationen) und `checkMesh -allRegions` (`Mesh OK.` auf Fluid + Solid) in Real-OpenFOAM verifiziert; verifiziert via [`test_sprint3_features_and_scale.py`](tests/test_sprint3_features_and_scale.py) (`L0 28 passed in 48.08s`, `L1 197 passed in 181.15s`).

---

## Phase 2.5: Dual-Mode Matrix-Free / Block-Coupled C++20/CUDA Solver & `.mphys` Streaming

*(Gemäß [`literature_survey_2026.md` §9.18–9.23, Kap. 10](resources/papers/literature_survey_2026.md) und [`SUGGESTIONS_BACKEND.md` §13–15](SUGGESTIONS_BACKEND.md))*

* [x] **Primärer Standard — Matrix-Free / Block-Coupled Newton-Krylov & Erweiterter All-Mach/Multiphysik-Solver (`backend/solver/native/`):**
  * **Enzyme / FD JFNK (`FGMRES` / `BiCGStab(2)`):** Matrixfreies $\mathcal{J}\mathbf{v} = \frac{\partial\mathbf{R}}{\partial\mathbf{U}}\mathbf{v}$ in $\mathcal{O}(N)$ VRAM mit unterrelaxations- und zeitschritt-konsistentem Rhie-Chow, Body-Force-WLS-Randdruck (`jfnk_solver.cpp`) und diagonal skaliertem Anderson-Mixing `AA(m)`.
  * **Sprint 2.5D Real-Mesh GPU-FGMRES (`device_mesh.cuh`, `fvm_gpu_precond.cu`):** Persistenter 8-Slot-Pool (`Meng et al.`), strikte 6-reguläre-Faces-`X-MCGS`-Zellmaske, FP64-outer `FGMRES(16)` (ohne Host-Roundtrip in den Reduktionen), `Q6_NEWTON` / `ISAI0` / `X_MCGS` + optionaler Thomas-Line-Sweep.
  * **Vorgezogene Multiphysik & Kompressible EOS (`flow_solver_ex.cpp`, `compressible_solver.cpp`, `thermo_eos.hpp`):** Zelllokale SoA-Felder (`rho_cell`, `psi_cell`, `mu_eff`, `kappa_eff`, `cp_cell`), Idealgas / geschlossene $w=\sqrt{T}$-Peng-Robinson-EOS / Stiffened Gas mit $p_{\text{abs}}=p_{\text{ref}}+p'$, `ECKEP+HES` & `AllMach-HLLC` + 2-Pass-`eMOOD` (SSP-RK3), 7 Turbulenzmodelle (`k-omega SST`, `SA-noft2`, `Realizable k-epsilon`, `WALE`, `Vreman`, `SST-IDDES`, `SA-IDDES` + Spalding/Jayatilleke All-$y^+$ + $f_{r1}$ + LCTM-$\gamma$ + Sarkar) und 5 Rheologie-/Porous-Modelle (inkl. analytischer Rang-1-Darcy-Forchheimer-Tangente). *(Zweistufiger `CPR` & `AL-SIMPLE` für steife Mehrkomponenten-Chemie folgen in Phase 3).*
* [x] **Leichtgewichts-Modus — Transientes Segregiertes PISO / Fractional-Step & Harmonic Balance (`harmonic_balance.cpp`):**
  * Mit Multi-Pass Rhie-Chow Re-Evaluation (`Snippet 15`), Kinetische-Energie-erhaltender (KEP) Konvektion, viskoser Transponierten-/Spur-Spannung und spektraler Zeitkollokation (`HarmonicBalanceDriver`, Womersley-validiert).
* [x] **Mixed-Precision AMG / FP32-FP64 (`FP32` innen / `FP64` außen) + `AA(m)`:**
  * Normierte Defekt-Skalierung gegen `FP32`-Underflow, GPUs `sm_61` / `sm_80` / `sm_89` parity-geprüft (`< 1e-9`) und skalierte Anderson Acceleration `AA(m)` (`Snippet 24`).
* [x] **Option-A Brücken- & Audit-Abschluss (`AUD-023`, `AUD-024`, `AUD-027`, `AUD-030`, `P0–P4`-Orakel & Sprint-3 `MeshEngine`-Pipeline):**
  * Collapsible/invertierte Zellklassifikation (`AUD-023`), natives 2D-`mesh_2d_polygon`-Layout (`AUD-030`), exakte 3D-Swept-Volume-Simpson-DGCL & Gegenrand-ALE (`AUD-024`), strikte Planarisierung (`P2 <= 1e-12`) + coplanares `(owner, neighbour)`-Merging (`AUD-027`), löserfreies `P0–P4`-Exaktheitsorakel (`compute_polynomial_exactness` in [`invariants.py`](backend/meshing/invariants.py)) sowie End-to-End-Pipeline `MeshEngine.mesh_with_sprint3_pipeline` in [`mesh_engine.py`](backend/meshing/mesh_engine.py).
* [x] **Rust High-Speed I/O (`foam_fast_io` mit `catch_unwind`, `panic="unwind"` & `i64`-Parität, `AUD-034`) + `CFDFLD03` In-Situ SPMC-Ring (`SUGGESTIONS_BACKEND.md` §13.3):**
  * Über [`foam_reader.py`](backend/native_rust/foam_reader.py) (`prefer_rust=True`) live angebundene Rust-C-ABI + lock-freier Triple-Buffer Shared-Memory SPMC-Ring ([`spmc_ring.rs`](backend/native_rust/foam_fast_io/src/spmc_ring.rs)) sowie In-Situ-Extraktoren (Plane-Slicer, Cardano-$\lambda_2$/$Q$, Streamlines, WSS, Randkräfte in `insitu_postproc.cpp`).

---

## Phase 3: Die 13 Multiphysik-Module & Natives Rust `wgpu + egui` CAE-Cockpit

*(Deklarativ spezifiziert über `ModuleSpec` + Port-Hamiltonsche Dirac-Leistungs-Ports $(e_\alpha, f_\alpha)$ mit $\dim(e\cdot f) = [\text{W}]$, `Snippet 23`)*

* [x] **Cluster A — Thermal, Turbulence (Phase 3A), Porous, Radiation/CHT (Phase 3B) & Reacting Flows (Phase 3D) (`Snippets 16, 24, 29, 34, 35, 37, 38`):**
  * **Turbulence & All-$y^+$ Walls (`flow_solver_ex.cpp`):** 23 Turbulenzmodelle (inkl. $k\text{-}\omega$ SST, `SA-noft2`, `GEKO`, `QCR`/`EARSM`/`RSM`, 3-/4-Gleichungs-Transition, WALE-LES, IDDES) + Spalding-Newton-$u_\tau$ & Jayatilleke-$P(Pr,Pr_t)$.
  * **Multi-Region CHT & GPU/CPU Radiation (`radiation_cht_solver.cpp`, `fvm_radiation_cuda.cu`):** Konormale $3\times 3$-SPD-Tensor-CHT + $R_{\text{contact}}$ + Aitken-$\Delta^2$ Robin-Robin + P1-Marshak, GCL-pixeliertes $S_8$-`fvDOM` mit Sinkhorn-Knopp-Spiegelreflexion, Smith-(1982)-WSGGM und BVH-`S2S` (inkl. GTX-1070-CUDA-Kernen).
  * **Species & Stiff Chemistry (`chemistry_solver.cpp`):** GRI-3.0 `H2/O2/Ar` & `CH4/Air`, exakte analytische Troe/SRI/variable-$c_p$-Jacobi-Matrix, `ROS3P` & lineares M-Matrix-`MPRK22(alpha)`, `EDC`/`PaSR`-TCI, Wilke/Hirschfelder-Curtiss + positivitätserhaltendes Soret & Bosanquet/Thiele-Wandkatalyse.
* [x] **Cluster B — Compressible Real-Gas, Multiphase VOF/CSF/Cavitation/DPM/Wall-Film (Phase 3E) & OPMIS SPH-FVM (`Snippets 27, 39, 40`):**
  * **All-Mach & Real-Gas (`compressible_solver.cpp`):** Newton-freie quadratische Peng-Robinson-EOS in $w = \sqrt{T}$, All-Mach HLLC / `ECKEP+HES` & 2-Pass-`eMOOD`.
  * **Multiphase VOF, Cavitation & DPM/EWF (`multiphase_vof_solver.cpp`):** 3D-Polyeder-`THINC/QQ` (`log_cosh_diff_stable`), iteratives Multi-Pass-`MULES`, 7-Term-Quartic-Krümmung + Balanced-Force-`CSF` (`p_rgh` mit Gas-Anchor + Face-Differenz-Defektkorrektur-PCG), alle 4 $C^1$-Patankar-Kavitationsmodelle (`Schnerr-Sauer`/`Kunz`/`ZGB`/`Lee`), $O(1)$-`CellFaceCSR`-DPM + Ranz-Marshall + Bai-Gosman + 2D-Wandfilm.
* [x] **Cluster C & Phase 3F — Acoustics (3C), Solid-FVM/FSI/ALE/AMI (3F), Battery Runaway, MHD, TPS Ablation, OPMIS SPH-FVM (3G) & IPC Multiphysics Bridge (`Snippets 23, 28, 36, 41, 42`):**
  * **Acoustics (`acoustics_solver.cpp`):** $2\times 2$-Block-`BSR2` Helmholtz-PML + $e^{-i\omega t}$-`CSL` (`ILU0`/`ISAI0`), Gor'kov-Strahlungskraft, Proudman-RANS-Rauschen & permeables/bewegtes Farassat-1A-FWH + Welch-PSD/Terzbänder.
  * **3D Solid-FVM, FSI & Turbomachinery (`solid_fsi_solver.cpp`):** Thermo-Elastizität + Total-Lagrangian SVK/Neo-Hookean PK1, Householder-Symmetrie, Newmark-$\beta$, Twice-MGS `IQN-ILS` + Dual-konservatives Wendland-$C^2$-RBF + Simpson-BDF2-DGCL, Fattal-Kupferman SPD Log-Conformation Euler'sche FSI & $4\times 4$-Rodrigues / $2\pi$-AMI / schiefsymmetrisches HB.
  * **Battery, MHD, TPS & OPMIS (`cluster_c_solver.cpp`):** 2-RC-Thevenin-ECM + 4-Stufen Hatchard-Spotnitz Thermal Runaway mit dynamischer SEI-Tunnelbarriere, Ni et al. stromerhaltende 4-Schritt-MHD, poröse PICA-Pyrolyse/Ablation mit Transpirations-Blowing $\psi_{\text{blow}}$ & Wendland-$C^2$ OPMIS MLS + Ghost-Wall-Vervollständigung.
  * **IPC-Brücke & Port-Hamiltonian-Dirac-Auditor (`multiphysics_pipeline.py`, `multiphysics_ipc.py`):** JSON-RPC-Endpunkte `physics.capabilities`, `solver.run_multiphysics` & `solver.start(solver_mode="multiphysics_cpp20")` inkl. Hardware-Discovery, Multi-Step-Chaining, Port-Hamiltonian SI/Passivitäts-Prüfung & Live-Rust-OS-SHM (`CFDFLD03` v3).
* [ ] **Natives Rust Desktop-Cockpit (`frontend/`, `wgpu + egui`, [`SUGGESTIONS_FRONTEND.md`](SUGGESTIONS_FRONTEND.md)):**
  * Zero-Sync Optimistic State Store, 7-Exponenten-SI-Einheitenprüfung im UI, topologie-unabhängige räumliche BC-Selektor-DSL, GPU-Clipping/Isoflächen/LIC-Shader und Git-freundliche Trennung von Projekt-Intent (`project.toml`) und Binär-Cache (`cache/*.mphys`).

---

## Phase 4: Hybride Adjoint-Optimierung (CAD/NURBS + SIMP/FOSM) & ASME V&V 20

* [x] **ASME V&V 20 Verifikations-Engine (`Snippets 26`, `Blueprint §3.4 Waffe 3`):**
  * Automatisches 3-Gitter-MMS-Orakel ($p_{\text{obs}} \ge 1{,}95$ auf verzerrten 3D-Polyedergittern durch implizite WLS-Gradienten-Einbettung $\mathbf{L}_{c,j}$ in $\mathbf{A}$) sowie Complex-Step- ($h_{\text{cs}} = 10^{-30}$) und Taylor-Restglied-Gate ($\mathcal{O}(\epsilon^2)$) für jeden Adjoint-Pfad.
* [x] **Hybride Reverse-FVM / Forward-CAD & STEP-NURBS Formoptimierung (`Snippet 22`, `literature_survey_2026.md` §9.17 & §9.21):**
  * Diskreter IFT-Adjoint $\mathcal{J}^T\boldsymbol{\psi} = -\nabla_{\mathbf{U}} L$ (inkl. Rhie-Chow-Mobilitätsableitung $\partial D_f/\partial\gamma$, `Snippet 17`) + Revolve-Checkpointing, direkt gekoppelt mit parametrischem `differentiable_cad.py`-DAG *und* direkter lokaler STEP-NURBS-Kontrollpunkt-Kontraktion ($\partial\mathbf{X}_s/\partial\mathbf{P}_{i,j} = R_{i,j}(u,v)\mathbf{I}_3$ unter Farin-$G^1/C^2$-Kollinearität).
* [x] **Thermo-Fluid SIMP/RAMP, Level-Set & Robuste FOSM-Optimierung (`Snippet 4–5`):**
  * Brinkman/RAMP-Interpolation, Kreisselmeier-Steinhauser-/Tropische Log-Sum-Exp-Aggregation, Svanberg-MMA, Hamilton-Jacobi-Level-Set und FOSM-Unsicherheitsquantifizierung ($\Phi_g = \mu_g + \kappa\sigma_g$), kombiniert mit globalem PSO/MIGA + lokalem L-BFGS Warm-Start.

---

## Phase 5 (Future Horizon): Verteilter MPI-Cluster (100M+ Zellen), In-Situ AI & Quantum-Ready CFD

* [x] **Phase 5A — Elektromagnetik, FreeMHD-DtN, All-Mach IMEX-MHD, Koopman-TDFN Batterie & PEMWE/PEMFC (`Snippets 45–46`):**
  * 3D-Polyeder FreeMHD Sphärisches DtN (SPD Woodbury-Cholesky), Low-$R_m$ `A-phi` mit `T_vec`-Korrektur + 2-Pass-Hodge (`div B < 1e-13`), All-Mach/All-Alfvén IMEX-MHD (4 Realgas-EOS + Überschall-Druckadvektion), Koopman-ROM P2D-TDFN (`M<=12`) + 400-CV SDIRK2 + gekoppelter ROS2-Runaway-Handoff, PEMWE/PEMFC + Leverett-J + Blasenblockade sowie 4 atomikfreie Gather-Only-CUDA-Kerne (`fvm_phase5a_cuda.cu`).
* [x] **Phase 5C — LPBF Schmelzen/Erstarren + Fresnel-Raytracing, High-Wi Viskoelastizität & 4-Wege-GPU `CFD-DEM`/`QMOM` (`Snippet 47`):**
  * Kahan-kompensiertes Enthalpie-Plateau-Stefan + Birikh-Marangoni + Multi-Bounce-Fresnel-Keyhole, Bernoulli-Fréchet Log-Conformation (`Wi=25`, `0.0` Entropie-Exzess, Oldroyd-B/Giesekus/PTT), 32-Band-MDR Cattaneo-Mindlin + 21-Bit-Morton-Hash + 4-Wege-Platelet-DEM, Adaptive Wheeler QMOM / Lognormal-EQMOM (`100 %` Hankel-Realisierbarkeit) sowie 4 Gather-Only-CUDA-Kerne (`fvm_phase5c_cuda.cu`).
* [x] **Phase 5D — 4-Regime Icing (`faMesh`), All-Knudsen `AP-DUGKS`/Charring-Ablation, LTNE/Biot & Monolithische Vibroakustik (`Snippet 48`):**
  * Buck-(1981)/Chilton-Colburn/Langmuir-Blodgett 4-Regime Messinger/Myers-Icing mit Gather-Only Runback-CSR (`< 1e-13`), All-Knudsen `AP-DUGKS` (Knudsen-Minimum, 4×4-Gram-Shakhov, Hybrid-`Kn_GLL`-RAM-Einsparung + CE-Kontinuität), 1D Charring-Pyrolyse/Ablation + Mickley-Blowing, LTNE/HEX, Monolithische Terzaghi-Biot Poroelastizität (inkl. Undrained-Stabilisierung), Monolithische komplexe `Solid-FVM <-> Helmholtz-PML` Vibroakustik (3D-PML-Koordinaten, Wirkleistungsbilanz `< 1e-13`, Added-Mass-Shift) sowie 4 Gather-Only-CUDA-Kerne (`fvm_phase5d_cuda.cu`).
* [x] **Phase 5E — Zero-Copy IPC (`CFDFLD04` Agnocast Slab + GPU-IPC/CUDA Graphs) & MPI-4.0 HPC-Layer Stufen 1–4 (`literature_survey_2026.md` §12.1–12.3):**
  * Rust `CFDFLD04` variabler Zero-Copy-SHM-Slab-Pool (`shm_slab.rs`, `4.115 FPS`, Windows `CreateEventW`/Unix Event-Wakeups, `0,018 ms` OS-Handle Dead-PID Crash-Reclamation), Zero-Copy GPU-IPC (`cudaIpcGetMemHandle` + 64-B `GpuIpcHandleDescriptor`) & Multi-Path 4-Stream CUDA Graphs (`fvm_gpu_ipc_cuda.cu`, live verifiziert auf GTX 1070 & Colab Tesla T4 bis `16,25 GB/s`), Remote Hilbert-Chunk FP16/XOR/zlib-Codec (`remote_chunk_codec.py`), non-blocking `AsyncCheckpointWriter` (`async_checkpoint.py`) sowie Dual-Backend MPI-4.0 HPC-Layer (`mpi_comm_backend.hpp`, `mpi_halo_plan.hpp`, `mpi_triple_overlap_amg.hpp`, `mpi_repartition_crux.hpp`) mit 2-Stufen-Halo, 3-Stream `Pipe-PCG`/`Pipe-BiCGStab` + Low-Sync FGS AMG + Coarse-Grid Rank-Agglomeration, CPU→GPU Matrix-Repartitionierung, CRUX-Lastbalancing & `GiccDoorbellContract`. Verifiziert im Production-Full-Tilt-Report ([2026-12-15_PRODUCTION_FULL_TILT_REPORT.md](docs/benchmarks/2026-12-15_PRODUCTION_FULL_TILT_REPORT.md)).
* [x] **Phase 5F — Rust IPC/Cluster Gateway & Remote Worker Daemon (`tokio` + `axum` + TLS/mTLS):**
  * Speichersicherer Single-Port-Drop-in-Ersatz für den Python-Control-Plane-Vertrag (`JSON-RPC 2.0`, HTTP `/health`/`/capabilities`/`/workers`/`/rpc`, RFC-6455 WebSocket & TCP-NDJSON, Konstantzeit-Bearer + striktes mTLS), direkter binärer `CFDFLD03`-Hilbert-Chunk-Transport (`FP16_XOR_ZLIB`/`F32_XOR_ZLIB`), lokaler `CFDFLD04`-SHM-Slab-Publisher (`foam_fast_io`) sowie schlanker Python-freier Remote-Worker-Daemon via direkter `libloading`-FFI gegen `cfd_solver_native.dll`/`.so`. Live verifiziert auf Windows & GCP `e2-micro` (`us-east1-b`, `5,29 MB` Gateway-RSS, `119 ms` Transatlantik-RTT) in [2026-12-16_RUST_GATEWAY_E2MICRO_REPORT.md](docs/benchmarks/2026-12-16_RUST_GATEWAY_E2MICRO_REPORT.md).
* [x] **Phase 5G — Verteilter Multi-Node Morton-SFC-Octree (`MPI_Exscan` + `MPI_Alltoallv` + Cross-Rank 2:1-Balance):**
  * 16-Byte `DistLeaf`-Spiegel (`distributed_octree_morton.hpp`), gewichtete `P+1`-Morton-Splitter mit `MPI_Alltoallv`-Migration, iterativer 1-Layer-Ghost-Austausch & Cross-Rank 2:1-Balance (`distributed_octree_mpi.hpp`), zusammenhängende globale Zell-/Flächen-IDs via `MPI_Exscan`, `FvmMeshLayout` `Seg0–Seg3`-Extraktion sowie FVM-Fluss-Paritäts-Orakel (`< 1e-13`). Verifiziert auf Windows (`6/6` pytest PASS) & echtem Multi-Process OpenMPI 5.0.10 in WSL2 (`np=1..8`, bit-identischer Morton-Hash, `0` Balance-Verletzungen) in [2026-12-17_DISTRIBUTED_MORTON_OCTREE_MPI_REPORT.md](docs/benchmarks/2026-12-17_DISTRIBUTED_MORTON_OCTREE_MPI_REPORT.md).
* [x] **Phase 5H — Zero-Copy C++20 ML-Bridge (`ONNX Runtime` C-API / `AIxeleratorService`):**
  * Dynamisch geladene offizielle Microsoft ONNX Runtime C-API (`ORT_API_VERSION = 20`, 0 Link-Time-Abhängigkeit, `tools/fetch_onnxruntime.py`), echtes In+Out Zero-Copy (`CreateTensorWithDataAsOrtValue`, `0,054 ms` auf 4.096 Zellen — `37×` unter dem `2 ms`-RWTH-Ziel), wiederverwendbare 64-B-aligned FP32-Workspaces für FP64-FVM-Felder, SPMD `work_group_comm` (`max_diff = 0.0`, 50 % Bandbreiten-Ersparnis), `TransolverRANS`-Warm-Start, `GLOBE`-Surrogate sowie `BATransolver`-AI-Poisson-Vorkonditionierer in FGMRES (`-40.6 %` bis `-51.8 %` Iterationen). Verifiziert in [2026-12-17_ML_BRIDGE_AIXELERATOR_REPORT.md](docs/benchmarks/2026-12-17_ML_BRIDGE_AIXELERATOR_REPORT.md).
* [x] **Phase 5I — `GLOBE`, `AdaLN-Transolver`, `CDA`/Resolvent, TopOpt-Konnektivität/Brinkman-SST & Natives NX-`.prt`-Parsing:**
  * Native C++20/OpenMP `GLOBE` Karras-Morton Barnes-Hut Pre-Mesh-Preview (`14,92 ms` für 5.120 Dreiecke, `E(3)`-invariant `< 1e-12`, IPC `geometry.preview_globe`) + Shifted-Log `AdaLN-Transolver` Warm-Start, `CDA` Sensor-Nudging & Adjoint-Inversion (`CS 1.05e-14`) + Shift-Invert Arnoldi/Resolvent-Adjoint (`dσ/dθ` `1.68e-12`, `dG/dθ` `2.86e-12`), TopOpt-Konnektivitäts-Diffusionsfeld (`CS 2.22e-16` / `3.19e-14`) + Brinkman-$k\text{-}\omega$-SST-Adjoint (`CS 1.01e-19`, `nut_solid = 0.0`) sowie lizenzfreier Siemens-NX-`.prt`-Parser (`SPLMSSTR` + ISO-14306 JT v9.4, `46/46` LOD0-Streams, `5,48 nm` Fehler vs. `TestCAD.stl`). Verifiziert in [2026-12-18_PHASE5I_GLOBE_CDA_TOPOPT_PRT_REPORT.md](docs/benchmarks/2026-12-18_PHASE5I_GLOBE_CDA_TOPOPT_PRT_REPORT.md).
* [ ] **Remote-Chunk-Streaming über QUIC (`Blueprint §1.4.6`):**
  * Progressives `.mphys`-Chunk-Streaming über QUIC mit XOR-Delta + LZ4/ZFP (WebSocket + `CFDFLD03` FP16/XOR/zlib steht bereits über `cfd_cluster_gateway`).
* [ ] **Quantum-Ready CFD Research Bridge:**
  * Block-Encoding-Export symmetrischer FVM-Operatoren für VQLS/HHL, QUBO/QAOA für diskrete Topologieoptimierung und Madelung-/QLBM-Forschungsmodule.
