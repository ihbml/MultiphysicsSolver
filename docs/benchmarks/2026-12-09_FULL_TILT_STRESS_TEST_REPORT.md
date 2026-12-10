# Full-Tilt Stresstest-Report — CFDSolver / MultiphysicsSolver

**Datum:** 2026-12-09 · **Commit:** `8d31c93` (`main`)  
**Hardware:** 20 physische CPU-Kerne · 63,8 GiB RAM · **NVIDIA GeForce GTX 1070** (`sm_61`, 15 SMs, 8 GiB VRAM, CUDA 12.9)  
**Native Build & C-ABI:** `[BUILD OK]` (`cfd_mesher_native.dll` + `cfd_solver_native.dll` Release, CUDA ON, alle 20 Solver-Structs & Mesher-ABI verifiziert)

---

## 1. Gesamtergebnis auf einen Blick

| Ebene | Umfang | Ergebnis | Laufzeit |
| :--- | :--- | :--- | ---: |
| **Native Build & C-ABI** | Mesher + Solver + CUDA 12.9 + 20 Structs | **PASS** (`[ABI OK]`) | 4,4 s |
| **Solver Phases 2.5A–3G + C-ABI + IPC + Phase 4 TopOpt** | Alle Solver-, CUDA-, C-ABI-, IPC- & Optimierungs-Suites | **93 / 93 PASS (100 %)** | 15,7 s |
| **Gesamte Repository-Pytest-Suite** *(ohne hängendes Tier 4 & `wsl_openfoam`)* | **1.224 Tests** aus 60+ Dateien (`tests/` + `backend/geometry/tests/`) | **1.192 PASS / 32 FAIL** (97,4 %) | 394,2 s |
| **Dedizierter Full-Tilt-Heavy-Stresstest (nach Fixes)** | 9 Subsysteme unter Last (CPU + GPU + Multi-Process OS-SHM) | **9 / 9 PASS (100 %, 0 FAIL)** | 7,6 s |

---

## 2. Dedizierter Full-Tilt-Stresstest (CPU + GTX 1070 CUDA + Rust OS-SHM)

| # | Subsystem | Status | Zeit | Gemessene Kernmetriken |
| :-: | :--- | :---: | ---: | :--- |
| 1 | **Hardware, C-ABI & Port-Hamiltonian Dirac** | **PASS** | 0,61 s | 20 Cores, 63,8 GiB RAM, GTX 1070 (`sm_61`), alle Dirac-SI-Kontrakte `True`, ABI `OK` |
| 2 | **Geometry SDF & Differentiable CAD DAG** | **PASS** | 0,02 s | 50.000 SDF-Abfragen (**2,46 Mio. Queries/s**), `CadComputationDAG` 9 Verts / 13 Faces |
| 3 | **Meshing 3D Skewed (24×24×24 = 13.824 Zellen)** | **PASS** | 3,89 s | 43.200 Faces, **127.255 Zellen/s**, `min_vol = 6,56e-5`, `assert_fvm_invariants` **PASS** |
| 4 | **Rust OS-SHM `CFDFLD03` v3 (2 OS-Prozesse)** | **PASS** | 0,78 s | 25.000 Zellen, 40 Frames, **188,0 FPS**, **0 Torn Reads**, sauberer Lease-Cleanup |
| 5 | **Solver Coupled 5×5 + CUDA 50k Parität** | **PASS** | 0,71 s | 768 Zellen: `res_u = 5,83e-8` (18 Iters); CUDA 50k: `max_err = 3,89e-16` (`cpu 9,9 ms` / `gpu 57,8 ms` inkl. PCIe) |
| 6 | **Phase 3B CUDA Radiation (GTX 1070)** | **PASS** | 0,07 s | P1 `5,55e-17` · fvDOM `4,06e-16` · S2S-BVH `4,39e-16` (CPU vs. GPU exakt!) |
| 7 | **Phase 3E DPM + Wall-Film (5.000 Partikel)** | **PASS** | <0,01 s | 5.000 Partikel via `CellFaceCSR`, `mass_balance_err = 4,26e-20` |
| 8 | **7-Modul-Kopplung (`MultiphysicsOrchestrator` + IPC)** | **PASS** | 0,45 s | Alle 7 Module (3A–3G) über 3 Warm-Start-Schritte: `all_finite=True`, `mhd_charge_res=0.0`, `port_hamiltonian_valid=True` |
| 9 | **Phase 4 TopOpt (240-Zellen 3D Da=10⁻⁷ + 12×8 CHT)** | **PASS** | 1,10 s | 240-Zellen 3D $\mathrm{Da}=10^{-7}$: `res = 1,52e-15`, Péclet `2,41e-5`; 12×8 CHT ($\alpha_{\max}=10^6$): `M_nd = 20,9 %`, Péclet `8,02e-4 < 1e-3` |

---

## 3. Im Stresstest entdeckte & direkt behobene Bugs (Commit `8d31c93`)

1. **Konvektiv-radiativer CHT-`NaN`-Bug (`backend/solver/native/src/radiation_cht_solver.cpp`):**
   - `outer_bdy_terms` fehlte der Upwind-Konvektions-Randfluss ($\dot{m}_f c_p T$) an Ein- und Auslässen (inkl. vorzeitigem `return` bei `TBC_ZERO_GRADIENT`), wodurch die Matrix bei `face_mass_flux != 0` die M-Matrix-Diagonaldominanz verlor.
   - Behoben inkl. Anderson-Finiteness-Guard und neuem Regressionstest `test_p3b_convective_radiative_p1_with_mass_flux` in `tests/test_solver_phase3b_radiation_cht.py`.
2. **C-ABI Zero-Length-Span Alignment (`backend/native_rust/c_abi_lake.py`):**
   - Leere NumPy-2.x-Arrays (`size == 0`) liefern sauber `CAbiSpan(ptr=0, len=0, ...)` → `tests/test_adversarial_m5c.py` jetzt 20/20 PASS.

---

## 4. Kategorisierte Übersicht der verbleibenden 32 Legacy-Pytest-Failures (von 1.224 Tests)

| Kategorie | Anzahl | Betroffene Dateien | Ursache |
| :--- | :---: | :--- | :--- |
| **A. Fehlender `checkMesh` in Standard-WSL-PATH** | 4 | `test_tier1_step3_cht_bl_io_mp.py` | Tests ohne `@pytest.mark.wsl_openfoam`-Marker |
| **B. Veraltete M1/M2-Defekt-Assertions (bereits gefixte Bugs)** | 5 | `test_challenger_m1_audit.py`, `test_challenger_m2_2_adversarial.py`, `test_challenger_m2_audit_1/2.py` | Erwarteten alte Bugs (`>30%` invertierte Normalen → jetzt `0%`; 15°-Inversion → jetzt `0`; alter Name `native_cpp20`) |
| **C. CAD-Farfield- vs. Solid-Volumen-Erwartung** | 9 | `test_cad_meshing_validation.py` (4), `test_challenger_m2_2_adversarial.py` (2), `test_mesher.py` (3) | Legacy-Tests prüfen Gesamtvolumen gegen reines Solid-Volumen; `MemoryError` in `test_cad_sketch_line_filtering` |
| **D. Fluent `.msh.h5` Zell-/Zonenzahl-Parität** | 3 | `test_tier1_step3_cht_bl_io_mp.py` (2), `test_tier2_boundaries_step3_mp.py` (1) | Externe `.msh.h5`-Dateien auf Disk enthalten andere Zellzahlen (`9.451.478` / `9.340.365`) |
| **E. Legacy-Mesher-/Audit-Kantenfälle** | 10 | `test_challenger_m1_audit*.py`, `test_challenger_m1_r2_2_adversarial.py`, `test_empirical_challenger_m2_1.py`, `test_challenger_m3_2_stress.py`, `test_challenger_wp4_adversarial.py`, `test_challenger_m2_audit_1.py` | Agglomerations-Multi-Faces, Zylinder-Wandnormalen, Bounding-Box-Aspect-Ratio, Slender-Body-`inlet` |
| **F. NX-Translator Bridge** | 1 | `backend/geometry/tests/test_bridge.py` | Externer RWTH-Siemens-NX-Lizenzserver nicht erreichbar |
| **G. `test_tier4_real_assets_and_parity.py`** | *(sep.)* | `tests/e2e_mesher_suite/test_tier4_real_assets_and_parity.py` | Laufzeit > 180 s ohne Ausgabe (Groß-Asset-/WSL-Parität) |

---

## 5. Status zu Google Colab (`colab-mcp`) & Node Clustering

- **`googlecolab/colab-mcp`:** Benötigt lokal `uv`/`uvx`, einen MCP-Config-Eintrag + Antigravity-Reload sowie eine interaktive Google-Anmeldung im Browser in einem offenen Colab-Notebook-Tab.
- **Multi-Node-Clustering:** Im aktuellen `backend/` existiert noch kein Multi-Node-MPI/gRPC/NCCL-Cluster-Layer (vorhanden: 4-Segment-Halo-Vorbereitung in `FvmMeshLayout`, Single-Node-OpenMP auf 20 Kernen, CUDA 12.9 und Multi-Process-OS-SHM `CFDFLD03` v3; `backend/solver/cluster_c.py` ist Physik-Cluster C).
