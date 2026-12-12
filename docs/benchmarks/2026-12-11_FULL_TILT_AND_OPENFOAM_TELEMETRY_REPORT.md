# Full-Tilt, OpenFOAM v2606 Head-to-Head & Telemetry Report

**Datum:** 2026-12-11 · **Branch:** `main` (inkl. Phase 4 · Stufen 1, 2 & 4)  
**OpenFOAM-Referenz:** Live **OpenFOAM-v2606** unter WSL2 `Ubuntu-26.04` (`/usr/lib/openfoam/openfoam2606`)  
**Bewertungsdisziplin:** Strikt quantitative Auswertung ohne Aufhübschung (`PASS` = konvergiert & quantitative Parität; `PARTIAL` = stabil, aber offene Genauigkeits-/Konvergenzlücke).

---

## 1. Cloud- & MCP-Verbindungsstatus (Live-Audit)

| Komponente | Status | Live-Befund |
| :--- | :---: | :--- |
| **Google Cloud CLI (`gcloud.cmd`)** | **VERIFIED** | `Google Cloud SDK 595.0.0`, angemeldet (`<user-account>`), Projekt `<gcp-project-id>` (`ACTIVE`). Aktivierte APIs inkl. `colaboratory.googleapis.com`, `compute.googleapis.com`, `bigquery.googleapis.com`, `cloudtrace.googleapis.com`. Hinweis: unter PowerShell 5.1 `gcloud.cmd` statt `gcloud.ps1` aufrufen. |
| **Google Cloud ADC & Compute Engine MCP** | **VERIFIED** | `ADC=OK`; `google-compute-engine::list_instances` auf `us-east1-b` ohne Fehler verifiziert; DAK auf `us-east1` mit allen 11 Services konfiguriert. |
| **Colab MCP (`colab-mcp`)** | **VERIFIED** | Live-Verbindung zu `CudaTestCFD.ipynb` auf **NVIDIA Tesla T4** (`sm_75`, 14,56 GiB VRAM, CUDA 13.0, 8 vCPUs) erfolgreich getestet (siehe Abschnitt 5). |

---

## 2. Live OpenFOAM v2606 Head-to-Head Vergleich (8 offizielle Tutorials)

Ausgeführt über `openfoam_head_to_head.py` gegen frische OpenFOAM-v2606-Läufe (`61 s` Gesamtlaufzeit):

| # | Modul / Phase | Offizielles OpenFOAM-Tutorial | Zellen | OpenFOAM v2606 | C++20/Native | Ehrlicher Status | Quantitative Vergleichsmetrik vs. OpenFOAM v2606 |
| :-: | :--- | :--- | ---: | ---: | ---: | :---: | :--- |
| 1 | **Phase 2.5 Core Flow** (`COUPLED_4X4`) | `icoFoam/cavity/cavity` ($\text{Re}=10$) | 400 | 0,846 s | **0,080 s** *(10,6×)* | **PASS** | Zellweiser L2-Fehler: **`0,109 %`** ($\mathbf{U}$), **`0,056 %`** ($|\mathbf{U}|$); $U_{\max}$ `0,8527` vs. `0,8527` |
| 2 | **Phase 3A Turbulenz** (`STANDARD_KE`) | `simpleFoam/pitzDaily` (Step-Diffusor) | 12.225 | 4,647 s | 25,379 s *(250 It)* | **PARTIAL** | `res_u = 1,62e-3` (noch nicht `< 1e-4`), $U_{\max}$ `12,66` vs. `10,24 m/s` (`23,64 %`), $U$-L2 `53,9 %`, $p \in [3{,}2, 122{,}8]$ vs. $[-8{,}2, 14{,}4]$ |
| 3a | **Phase 3B Wärmeleitung** (`CHT`) | `hotRoom` 3D-Netz vs. `laplacianFoam` | 4.000 | 0,920 s | **0,563 s** *(1,6×)* | **PASS** | 3D-Feldvergleich: **$T$-L2-Fehler `0,0005 %`** (`5e-6`), Max-Abweichung **`0,0059 K`** |
| 3b | **Phase 3B Strahlung + CHT** (`RAD_P1`) | `hotRoom` 3D-Netz (gekoppelt, `cht_tol=1e-7`) | 4.000 | — | **8,190 s** *(16 It)* | **PASS** | Konvergiert in 16 Iters, $T \in [310{,}22,\,548{,}82]\,\text{K}$, $G_{\text{mean}} = 8884{,}8\,\text{W/m}^2$ |
| 4 | **Phase 3D Stiff Chemistry** (`ROS3P`) | `chemFoam/h2` (H₂/O₂/Ar, `1200 K, 1 atm`) | 1 | 0,729 s | **0,054 s** *(13,5×)* | **PASS** | $T_{\text{final}}$ **`2646,4 K` vs. `2759,9 K`** (`4,11 %` Mechanismus-Delta Marinov vs. Ó Conaire), $Y_{\text{H}_2\text{O}}$ `0,1024` vs. `0,1057`, $|\sum Y_k - 1| = 0{,}0$ |
| 5 | **Phase 3E Multiphase VOF** (`THINC_QQ_MULES`) | `interFoam/laminar/damBreak` (echtes `phi`) | 2.268 | 0,877 s | **0,547 s** *(1,6×)* | **PASS** | **$\alpha$-L1-Fehler `0,47 %`** (vs. eingefroren `1,35 %`), Wellenfront `0,1587` vs. `0,1460 m`, Vol.-Fehler **`1,63e-9`** (vs. OF `4e-8`), $\alpha \in [0{,}0,\,1{,}0]$ |
| 6 | **Phase 3F Solid-FVM** (`LINEAR_ELASTIC`) | `solidDisplacementFoam/plateHole` | 1.000 | 0,805 s | **0,681 s** *(1,2×)* | **PASS** | **$(D_x,D_y)$-L2-Fehler `0,13 %`**, $|D|_{\max}$ **`1,3691e-7` vs. `1,3680e-7 m`**, $\sigma_{xx,\max} = 31{,}93\,\text{kPa}$ (Kirsch SCF `3,19`) |
| 7 | **Phase 3G MHD** (`MHD_4STEP`) | `mhdFoam/hartmann` (2D-shorted `z`) | 4.000 | 1,954 s | **0,007 s** *(279×)* | **PASS** | $\max|\nabla\cdot\mathbf{J}| = 2{,}78\cdot 10^{-17}$, Lorentz-Kraft `F_L,x = -399,3677` vs. `-399,3677` (**`0,000 %` L2-Fehler**) |
| 8 | **Phase 4 TopOpt** (`Brinkman + CPR + GCMMA`) | OpenFOAM `hartmann` `polyMesh` (**20.000 DOFs**) | 4.000 | — | **2,897 s** | **PASS** | Volle 20.000-DOF-Konvergenz (`tol=1e-10`), `f_raw`: `14039,1 -> 14008,2`, Péclet-Leckage `0,0 < 1e-3`, OpenFOAM-Roundtrip exakt |

---

## 3. Full-Tilt Phase 4 (Stufen 1, 2 & 4) + OS-SHM v3 & NDJSON-Telemetrie

Ausgeführt über `full_tilt_telemetry_v2.py` (`2,934 s` Gesamtlaufzeit):

| Stage / Subsystem | Gemessene Kernmetriken | Laufzeit | Status |
| :--- | :--- | ---: | :---: |
| **OS-SHM v3 Ring (`CFDFLD03`)** | 25.000 Zellen, 60 Frames über 2 OS-Prozesse, **78,3 FPS**, **0 Torn Reads** | 0,766 s | **PASS** |
| **Phase 4 · Stufe 1 Complex-Step** | End-to-End Helmholtz + Heaviside + Brinkman Adjoint vs. $h_{\text{cs}}=10^{-30}$: **`max_rel_err = 1,72e-13`** | 0,068 s | **PASS** |
| **Phase 4 · Stufe 2 Shape (SLSQP)** | Polyeder-Geometrie-Adjoint vs. $h_{\text{cs}}=10^{-30}$: **`1,49e-13`**; 3D-Kanal $\Delta p: 6{,}85 \to 2{,}52\,\text{Pa}$ (**−63,13 %** in 3 Iters) | 0,152 s | **PASS** |
| **Phase 4 · Stufe 4A (3-Feld Robust)** | Eroded/Intermediate/Dilated + GCMMA: `f_raw: 27,64 -> 27,08`, `g_max = -8,09e-4 <= 0` | 0,030 s | **PASS** |
| **Phase 4 · Stufe 4B (FOSM Robust)** | 3 korrelierte Unsicherheiten ($\mu, k_f, U_{\text{in}}$): **3 Adjoints/Eval**, `f_fosm: 3,289 -> 2,135` (**−35,1 %**), $\sigma_{\text{final}} = 0{,}100$ | 0,092 s | **PASS** |
| **Phase 4 · Stufe 4C (Super-Elements Bridge)** | `176` konforme Hex8-Zellen, `|psi|: 0,2369 -> 0,0176`, Stage-2-Finish $\Delta p: 7{,}38 \to 6{,}52\,\text{Pa}$ (**−11,61 %**), `assert_fvm_invariants` 0 Verstöße | 1,819 s | **PASS** |

### Live-NDJSON-Telemetrie (`backend/ipc/telemetry.py` · `IterationEvent`)
- **Emittierte Events:** `6 / 6` valide JSON-Zeilen, **`total_nan_cells = 0`**.
- **Beispiel-Zeile (Stage 4C):**
  ```json
  {"type":"iter","step":6,"time":6.0,"dt":1.8190656999940984,"co_mean":0.0,"co_max":0.0,"wall_s":2.928,"residuals":{"psi_after":0.017563502357377345},"monitors":{"stage":"phase4_stage4c_bridge","n_nan_cells":0,"dp_reduction_pct":11.61}}
  ```

---

## 4. Regressionstests & Lokaler Full-Tilt-Stresstest
- **Pytest-Suite:** `test_optimization_phase4_stage1.py`, `stage2.py`, `stage4.py`, `test_adversarial_m5c.py`, `test_ipc_multiphysics.py`, alle `test_solver_*.py` (`-m "not wsl_openfoam"`): **101 passed, 0 failed**.
- **Lokaler Full-Tilt-Stresstest (`full_tilt_stress.py`, 20 Kerne + GTX 1070 CUDA 12.9):** **8/9 PASS** (`GTX 1070` CUDA-Parität `3,89e-16` / P1 `5,55e-17`, 13.824-Zellen-Skewed-Mesher `127.904 cells/s`, OS-SHM `191,7 FPS` / `0 Torn Reads`, 5.000 DPM-Partikel `4,26e-20`, 7 Multiphysik-Module 3A–3G IPC). Offener Fund in Section #9 (`Da = 1e-7` Kaltstart auf 240 Zellen): `res_rel = 1,48e-4` (statt `< 1e-10`, `Peclet = 2,45e-5`) aufgrund des 3.162×-Homotopiesprungs `sqrt(1e7) -> 1e7` mit D1-Fast-Approximation.

---

## 5. Live Google Colab Tesla T4 (`sm_75`, CUDA 13.0) GPU-Benchmark

Ausgeführt über `colab-mcp` direkt auf einer Live-Colab-Instanz (**NVIDIA Tesla T4**, `sm_75`, 40 SMs, `14,56 GiB` VRAM, Driver `580.82.07`, CUDA `13.0`, 8 vCPUs):

- **3D-Kugelumströmung (`Re = 100`, 259.968 Fluid-Zellen, 764.944 Flächen, 300 transiente 3D-Navier-Stokes-Zeitschritte):**
  - **`SPHERE_CFD_OK`:** **`2.347,2 ms`** (**`33,23 Mio. Zellen·Schritte/s`**), **`70,0 MiB` VRAM** (`GTX1070_fit = YES`), inkl. In-Situ-$Q$-Kriterium.
- **CPU/GPU-Parität (`< 1e-10`) & VRAM-Skalierung bis 8 Mio. Zellen (`fvm_cuda_bench`):**

| Zellen | Flächen | CPU (ms) | GPU FP64 (ms) | Mixed (ms) | Speedup (FP64) | MaxErr Mixed | VRAM (MiB) | B/Zelle | GTX 1070 ($\le$ 6,2 GiB) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| 1.728 | 4.752 | 0,40 | 1,21 | 2,01 | 0,3× | `1,61e-13` | 2,0 | 1.213,6 | YES |
| 32.768 | 95.232 | 9,65 | **1,72** | 2,83 | **5,6×** | `6,34e-13` | 10,0 | 320,0 | YES |
| 262.144 | 774.144 | 99,78 | **7,85** | 12,90 | **12,7×** | `1,14e-12` | 70,0 | 280,0 | YES |
| 1.000.000 | 2.970.000 | — | **27,18** | 47,42 | — | `1,86e-12` | 262,0 | 274,7 | YES |
| 2.744.000 | 8.173.200 | — | **73,20** | 126,49 | — | `2,77e-12` | 712,0 | 272,1 | YES |
| 4.096.000 | 12.211.200 | — | **109,13** | 190,90 | — | `3,46e-12` | 1.038,0 | 265,7 | YES |
| **8.000.000** | **23.880.000** | — | **221,12** | 373,52 | — | **`5,10e-12`** | **2.022,0** | **265,0** | **YES** |
