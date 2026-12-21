# Ansys Fluent — Algorithmische Inspirationen & Architektur-Vergleich für `CFDSolver`

> **Stand:** 2026-12-21  
> **Zweck:** Clean-Room-Abgleich öffentlich dokumentierter Algorithmen und Architekturprinzipien von Ansys Fluent gegen unseren eigenen C++20/CUDA-Solver (`backend/solver/native/` & `backend/meshing/`).  
> **Status:** Analyse & Umsetzungs-Roadmap (keine Code-Änderungen in diesem Dokument).

---

## 1. Methodik, Clean-Room-Abgrenzung & Bewertung lokaler Installationsdateien

Für diesen Bericht wurden **keine** lokalen proprietären Ansys-Dateien, Header, Skripte oder Binärbibliotheken geöffnet, gelesen oder dekompiliert. Sämtliche technischen Aussagen basieren ausschließlich auf:

1. **Öffentlich zugänglichen Fachpublikationen** (Rhie & Chow 1983, Hutchinson & Raithby 1986, Venkatakrishnan 1995, Pope 1997, Nicoud & Ducros 1999, Menter 2003/2019/2020, Shur et al. 2008),
2. **Öffentlich referenzierten Konzepten des Ansys Fluent Theory Guide**,
3. **Host-verifizierten öffentlichen Engineering-Blogs** von NVIDIA (`developer.nvidia.com`),
4. **Direktem Quelltext-Audit unserer eigenen C++20/CUDA-Implementierung** unter `backend/solver/native/`.

### Warum ein Blick in lesbare Dateien einer lokalen Ansys-Installation praktisch nichts bringt

1. **Der eigentliche Solver-Kern steht nicht in den Klartext-Dateien:** Die rechen- und stabilitätsentscheidenden Algorithmen (Coupled AMG, Matrix-Assemblierung, Rhie-Chow, Live-GX CUDA-Kerne, Mosaic-Poly-Hexcore-Mesher, SBES-Shielding) liegen ausschließlich kompiliert vor. Lesbare UDF-Header (`udf.h`, `mem.h`, `sg.h`) oder Cortex/Scheme-Skripte (`.scm`) beschreiben lediglich ältere C-Makro-/Thread-APIs (`C_U`, `F_FLUX`) und UI-Verdrahtung. Unsere moderne SoA-Datenstruktur (`FvmMeshLayout` + `CellFaceCSR` + 4-Segment-Split) ist architektonisch bereits deutlich cache- und SIMD-freundlicher.
2. **Die mathematischen Verfahren sind öffentlich publiziert:** Alle relevanten Konzepte — WFGC, HOTR, getrennte Fluid-/Solid-Pseudo-Zeitskalen, Additive-Correction-/Flex-Cycle-AMG, Venkatakrishnan-/MDLP-Limiter, GEKO, SBES, Hybrid Laplace Initialization und ISAT — sind vollständig in Fachliteratur und öffentlich dokumentierten Theorie-Beschreibungen nachvollziehbar.
3. **Clean-Room-Schutz für das öffentliche Repository (`ihbml/MultiphysicsSolver`):** Auch Klartext-Header, Skripte und Handbücher einer lokalen Installation unterliegen EULA und Urheberrecht. Eine strikte Trennung (öffentliche Mathematik + eigene Implementierung) hält unsere Codebasis rechtlich sauber; zudem greift die Agent-Sandbox ohnehin nicht außerhalb des Workspaces zu.
4. **Wo die lokale Fluent-Installation den größten legalen Nutzen bringt (Black-Box-Benchmarking):** Direkte Kopf-an-Kopf-Vergleiche auf identischen Geometrien und Randbedingungen — Residuenabfall pro Iteration, Wall-Clock-Zeit, Peak-RAM, $C_d$, $C_l$, $\Delta p_0$, $T_{\max}$, $y^+$ sowie Mesh-Qualität (`OQ`, `Skewness`, `Non-Ortho`) — analog zu `tools/mesher_fluent_bench.py`.

---

## 2. Executive Gap-Matrix: Publizierter Fluent-Stand vs. unser `CFDSolver`

| # | Bereich | Publiziertes Fluent-Prinzip | Unser Ist-Stand (exakter Einstiegspunkt) | Priorität | Erwarteter Hebel |
|---:|---|---|---|---|---|
| 1 | Gradienten & Flächenqualität | Precomputed WLS, differenzierbare Limiter & **Warped-Face Gradient Correction (WFGC)** | `fvm_operators.hpp:147-240` baut 3×3-WLS pro Aufruf neu; kein Limiter, kein WFGC | **P0** | 5–15× schnellere Grad-Kernels + Genauigkeit auf Cut-Cells/Polyedern |
| 2 | Konvektion / Stabilität | **High-Order Term Relaxation (HOTR)** für 2nd-Order-Upwind/QUICK | `coupled_assembly.hpp:235-245` addiert `u_ho - u_upw` ungedämpft (`1.0`); `flow_solver_ex.cpp` im Impuls teils 1st-Order | **P0** | Stabile 2nd-Order-Konvergenz auf Rezirkulationen (`pitzDaily`) |
| 3 | Coupled Pseudo-Time (CHT) | Getrennte **Fluid- & Festkörper-Zeitskalen** ($\Delta\tau_{\text{fluid}}, \Delta\tau_{\text{solid}}$) inkl. Rotation/Kompressibilität | `coupled_assembly.hpp:373-389, 431-444` überspringt Festkörper (`region != 0`); keine $\boldsymbol{\omega}$-/$c$-Skala | **P0** | Deutlich steifere, schnellere CHT- & MRF-Konvergenz im `COUPLED_5X5` |
| 4 | Initialisierung | **Hybrid Initialization** (Laplace-Potential-Startfeld $\nabla^2\Phi=0$) | `coupled_solver.cpp:71-103`, `flow_solver_ex.cpp:108-178` starten aus konstantem Feld | **P0** | 20–40 % weniger äußere Iterationen, weniger Start-Divergenz |
| 5 | Linearlöser / AMG / CPR | **Additive Correction Flex-Cycle AMG**, Block-SGS/ILU(0)-Glätter, Semi-Coarsening | `amg_precond.hpp:168-214`: fester V-Cycle + Jacobi/Chebyshev; `coupled_preconditioners.hpp:40-70`: 7 Heap-Allokationen pro FGMRES-Iter + Block-Jacobi | **P0** | 3–10× schnelleres `TwoStageCPR` & robust bei Grenzschichten ($AR \ge 100$) |
| 6 | Druck-Geschw.-Kopplung | **Body-Force-Weighted / PRESTO!** & richtungsabhängige Mobilität | `coupled_assembly.hpp:203-213, 376`: skalares isotropes `d_mob[si] = vol_i / a_p`; kein expliziter $\mathbf{f}_b$-Abzug | **P1** | Exakte Hydrostatik/Zentrifugalkraft-Balance (`hotRoom`, MRF, Drall) |
| 7 | GPU-Architektur | **Live-GX-Prinzip**: vollständige äußere Schleife GPU-resident, Hybrid-Precision, `gpu_async` | `gpu_linear_solver.hpp`: nur skalarer Linearlöser-Offload über PCIe (wie Fluent 2014/AmgX) | **P1** | Beseitigt PCIe-Flaschenhals; nutzt auch Consumer-GPUs (1:32 FP64) |
| 8 | Turbulenzmodellierung | **GEKO** (6 orthogonale Parameter + ML-Feld-Tuning) & **SBES**-Stress-Blending | `turbulence_rans.hpp` & `turbulence_les_des.hpp`: SST, BSL, $f_{r1}$, QCR, All-$y^+$, WALE, Vreman, SST/SA-IDDES vorhanden | **P1** | Direkte Anbindung an `ml_bridge_aixelerator`/Adjoint + sauberere RANS→LES-Zone |
| 9 | Meshing & AMR | Konforme Polyeder-Übergänge (**Mosaic**) & **PUMA**-Polyeder-AMR | `optimization`-Branch: Hexcore + Strategy-C-BL (`OQ min ≥ 0.25`, `0` gefaltet) | **P2** | 20–40 % weniger Flächen/RAM im Übergang Prism↔Hexcore + dynamisches AMR |
| 10 | Steife Chemie & Steuerung | **ISAT** (Pope 1997) & adaptive CFL-/URF-Automatik | `chemistry_kinetics.hpp`: Direktintegration pro Zelle; `coupled_solver.cpp:246-253`: einfaches SER-CFL | **P2** | 10–100× schnellere steife Verbrennung + robustere Auto-Steuerung |

---

## 3. Top 10 Konkrete Algorithmische Inspirationen (mit Formeln & Code-Einstiegspunkten)

### #1 (P0) — Precomputed WLS-Gewichte, differenzierbarer Limiter & Warped-Face Gradient Correction (WFGC)

* **Unser Ist-Stand:** In [`backend/solver/native/include/fvm_operators.hpp:147-240`](../backend/solver/native/include/fvm_operators.hpp#L147-L240) baut `compute_gradients_wls` für jede Zelle bei **jedem** Aufruf (in `coupled_assembly.hpp` 5× pro Newton-Schritt!) die $3\times 3$-Normalenmatrix $\mathbf{G}_i$ neu auf und löst sie per Gauß-Elimination. Es gibt weder einen Gradienten-Limiter noch eine Korrektur für nicht-planare (warped) Polyederflächen.
* **Algorithmische Inspiration:**
  1. **Statische WLS-Gewichtsvektoren einmalig pro Mesh** in `FvmMeshLayout` vorberechnen:
     $$\mathbf{L}_{i,k} = \mathbf{G}_i^{-1}\bigl(w_k\,\Delta\mathbf{x}_{i,k}\bigr), \qquad w_k = \|\Delta\mathbf{x}_{i,k}\|_2^{-2}$$
     Die Gradientenberechnung reduziert sich pro Zelle auf reine FMA-Skalarprodukte:
     $$(\nabla\phi)_i = \sum_{k \in \mathcal{N}(i)} \mathbf{L}_{i,k}\,(\phi_k - \phi_i)$$
     *(Hinweis: Auf der `optimization`-Seite existiert die gleiche Idee bereits als Fix für `opt_mesh_view.hpp` — im Hauptsolver `fvm_operators.hpp` fehlt sie noch.)*
  2. **Glatter Venkatakrishnan-Limiter (1995)** statt hartem Barth-Jespersen-Clip (wichtig für $C^1$-Differenzierbarkeit in unserem JFNK-/Adjoint-Kern!):
     $$\psi_i = \min_{f \in \mathcal{F}(i)} \frac{\Delta_{\max}^2 + \epsilon^2 + 2\,\Delta_{\max}\Delta_f}{\Delta_{\max}^2 + 2\Delta_f^2 + \Delta_{\max}\Delta_f + \epsilon^2}, \qquad \epsilon = (K h_i)^{3/2}$$
  3. **Warped-Face Gradient Correction (WFGC):** Für nicht-planare Cut-Cell- und Polyederflächen (großer Abstand zwischen Mittelpunkts-Dreiecksflächen und nominellem Flächenschwerpunkt) addiert WFGC einen geometrischen Korrekturterm aus den projizierten Knotenfehlern bzw. einer Hilfsflächenzerlegung auf die Green-Gauss-/WLS-Flächengewichte, sodass konstante und lineare Felder selbst auf stark verwundenen Flächen zweiter Ordnung exakt bleiben.
* **Einstiegspunkte:** `fvm_mesh_layout.hpp` (Speicher für `wls_weights`), `fvm_operators.hpp:147-240`, `coupled_assembly.hpp:108-121`.

---

### #2 (P0) — High-Order Term Relaxation (HOTR)

* **Unser Ist-Stand:** [`backend/solver/native/include/coupled_assembly.hpp:235-245`](../backend/solver/native/include/coupled_assembly.hpp#L235-L245) fügt die Deferred-Correction-Differenz `b_loc[c] -= mf * (u_ho - u_upw) - nonorth_f` ungedämpft (`1.0`) auf der rechten Seite hinzu. In [`backend/solver/native/src/flow_solver_ex.cpp`](../backend/solver/native/src/flow_solver_ex.cpp) bleibt der Impuls auf komplexen Netzen zudem teils auf 1.-Ordnung-Upwind, um Oszillationen zu vermeiden.
* **Algorithmische Inspiration:** Statt auf 1.-Ordnung-Upwind zurückzufallen (starke numerische Diffusion in Scherschichten wie `pitzDaily`), wird der explizite Higher-Order-Defekt getrennt über die äußeren Iterationen relaxiert:
  $$\mathbf{R}_{\text{HO}}^{(k)} = (1 - \alpha_{\text{HOTR}})\,\mathbf{R}_{\text{HO}}^{(k-1)} + \alpha_{\text{HOTR}}\,\mathbf{R}_{\text{HO}}^{\text{raw}}$$
  Typische Startwerte aus der Praxis: $\alpha_{\text{HOTR}} \approx 0.25$ (stationär auf schiefen/groben Netzen) bzw. $0.75$ (transient), automatisch gegen $1.0$ ansteigend, sobald das Residuum um 2 Dekaden gefallen ist. Bei Konvergenz ($\mathbf{R}_{\text{HO}}^{(k)} = \mathbf{R}_{\text{HO}}^{(k-1)}$) verschwindet der Relaxationsfehler exakt — volle 2.-Ordnung-Genauigkeit bleibt erhalten.
* **Einstiegspunkte:** `coupled_assembly.hpp:235-245`, `coupled_solver.cpp` (State-Puffer `r_ho_prev`), `flow_solver_ex.cpp`.

---

### #3 (P0) — Getrennte Fluid- & Festkörper-Pseudo-Zeitskalen im `COUPLED_5X5`-CHT-Löser

* **Unser Ist-Stand:** In [`backend/solver/native/include/coupled_assembly.hpp:373-389`](../backend/solver/native/include/coupled_assembly.hpp#L373-L389) und [`431-444`](../backend/solver/native/include/coupled_assembly.hpp#L431-L444) wird die Pseudo-Zeitskala `dtau_cell` nur für Fluidzellen berechnet (`if (region[si] != 0) continue;`). Im Fluid fehlen zudem explizite Raten für starke Rotation (MRF) und Schallgeschwindigkeit.
* **Algorithmische Inspiration:** Da unsere stationäre Defekt-Gleichung `rhs_defect = rhs_steady - A_steady * x` (Zeile 404–426) bereits **strikt unabhängig** von `dtau_cell` ist, lassen sich physikalisch getrennte lokale/globale Zeitskalen ohne Genauigkeitsverlust auf die Jacobimatrix legen:
  * **Fluid-Zeitskala** (Minimum aller charakteristischen Raten):
    $$\Delta\tau_{\text{fluid},i} = \mathrm{CFL}_{\text{fluid}} \cdot \min\left(\frac{h_i}{\|\mathbf{u}_i\|},\;\frac{\rho_i h_i^2}{\mu_{\text{eff},i}},\;\sqrt{\frac{h_i}{\beta |\mathbf{g}|\,\Delta T_i}},\;\frac{1}{2|\boldsymbol{\omega}|},\;\frac{h_i}{c_i}\right)$$
  * **Festkörper-Zeitskala** (reine Wärmeleitung, kein $\mathbf{u}$!):
    $$\Delta\tau_{\text{solid},i} = \mathrm{CFL}_{\text{solid}} \cdot \frac{\rho_s c_{p,s} L_{s,i}^2}{k_{s,i}}, \qquad \mathrm{CFL}_{\text{solid}} \gg \mathrm{CFL}_{\text{fluid}}$$
  Dadurch werden Festkörper mit niedriger thermischer Diffusivität in gekoppelten CHT-Fällen (z. B. `chtMultiRegionFoam`-Parität, Turbinenschaufeln, Kühlkörper) um Größenordnungen schneller thermisch auskonvergiert, ohne den Fluid-Schritt zu destabilisieren.
* **Einstiegspunkte:** `coupled_assembly.hpp:373-389, 431-444` (`dblk.m[4][4] += rho_s * cp_s * vol_i / dtau_solid`).

---

### #4 (P0) — Hybrid Initialization (Laplace-Potential-Startfeld)

* **Unser Ist-Stand:** [`backend/solver/native/src/coupled_solver.cpp:71-103`](../backend/solver/native/src/coupled_solver.cpp#L71-L103) und [`backend/solver/native/src/flow_solver_ex.cpp:108-178`](../backend/solver/native/src/flow_solver_ex.cpp#L108-L178) starten aus dem übergebenen (meist konstanten) Anfangsfeld.
* **Algorithmische Inspiration:** Vor Iteration 0 wird in wenigen Millisekunden eine lineare Laplace-Gleichung für ein Geschwindigkeitspotential $\Phi$ über unseren bereits existierenden `AMG`-Löser gelöst:
  $$\nabla^2 \Phi = 0, \qquad \frac{\partial\Phi}{\partial n}\Big|_{\text{in/out}} = \mathbf{u}_{\text{BC}}\cdot\mathbf{n}, \qquad \frac{\partial\Phi}{\partial n}\Big|_{\text{wall}} = 0$$
  Daraus folgen $\mathbf{u}^{(0)} = \nabla\Phi$ (weitgehend divergenzfrei und konturfolgend!), ein glattes Startdruckfeld $p^{(0)}$ über die Bernoulli-Schätzung sowie ein harmonisch interpoliertes $T^{(0)}$ zwischen heißen/kalten Rändern. Gerade bei komplexen Kanälen, Umlenkungen und Turbinenbeschaufelungen senkt das die benötigte Zahl teurer äußerer Navier-Stokes-Iterationen spürbar (typisch 20–40 %) und verhindert frühe `p`/`T`-Überschwinger.
* **Einstiegspunkte:** Neue Hilfsfunktion `initialize_hybrid_laplace(...)` in `include/fvm_bc_common.hpp`, aufgerufen optional vor der Schleife in `coupled_solver.cpp` und `flow_solver_ex.cpp`.

---

### #5 (P0) — AMG-Ausbau: Flex-Cycle, Multi-Color SGS / Block-ILU(0), Semi-Coarsening & allokationsfreies `CPRWorkspace`

* **Unser Ist-Stand:**
  * [`backend/solver/native/include/amg_precond.hpp:168-214`](../backend/solver/native/include/amg_precond.hpp#L168-L214) nutzt einen **festen V-Cycle** mit `smooth(..., 2)` (Jacobi/Chebyshev, Diagonal-`l1`-Skalierung) und isotroper Stärke-Schwelle `0.25f`.
  * [`backend/solver/native/include/coupled_preconditioners.hpp:40-70`](../backend/solver/native/include/coupled_preconditioners.hpp#L40-L70) allokiert in **`TwoStageCPR::apply`** bei **jeder einzelnen FGMRES-Iteration** 7 neue `std::vector` (`rp`, `zp`, `azp`, `r_corr`, `z_loc`, plus Rückgabevektoren von `apply_fp32`), und Stage 2 glättet lediglich mit 2 Sweeps lokalem `BlockJacobiSmoother` ohne Kopplung zu Nachbarzellen.
* **Algorithmische Inspiration (Hutchinson & Raithby 1986, Additive-Correction-AMG):**
  1. **Allokationsfreies `CPRWorkspace`:** `rp`, `dp`, `zp`, `azp`, `r_corr`, `z_loc` und `AMGWorkspace` einmalig im Konstruktor/Solver-State anlegen.
  2. **Flex-Cycle statt starrem V-Cycle:** Auf jeder Ebene wird nach einem Vor-Sweep die relative Residuenabnahme $\rho_r = \|r^{(k)}\| / \|r^{(k-1)}\|$ gemessen; erst bei Stagnation ($\rho_r > \beta \approx 0.7$) steigt das Verfahren zum Grobgitter ab (und wiederholt dort bedingt bis zur Zielreduktion $\alpha \approx 0.1$). Das reduziert Grobgitter-Overhead in gut konditionierten Schritten und steigert Robustheit in steifen Phasen.
  3. **Besserer Glätter:** Statt reinem Jacobi/Block-Jacobi ein **Multi-Color Symmetric Gauss-Seidel (SGS)** (auf CPU/GPU parallel!) oder **Block-ILU(0)** als Stage-2-Glätter in `TwoStageCPR`.
  4. **Anisotropes Semi-Coarsening:** In Grenzschichten mit $AR = 100\text{–}1000$ sind die Matrixkoeffizienten senkrecht zur Wand $10^4\times$ stärker als tangential — Stärke-basierte Aggregation entlang dieser Kopplung (statt rein geometrisch) verhindert Kollaps der Konvergenzrate.
* **Einstiegspunkte:** `amg_precond.hpp:168-214`, `coupled_preconditioners.hpp:22-71`.

---

### #6 (P1) — Body-Force-Weighted Druckinterpolation, PRESTO! & anisotrope Rhie-Chow-Mobilität

* **Unser Ist-Stand:** [`backend/solver/native/include/coupled_assembly.hpp:376`](../backend/solver/native/include/coupled_assembly.hpp#L376) speichert die Rhie-Chow-Mobilität als **skalare isotrope** Größe `d_mob[si] = vol_i / a_p`, und die Druck-Flächeninterpolation berücksichtigt Volumenkräfte ($\rho\mathbf{g}$, Zentrifugal-/Corioliskräfte) nur indirekt über einseitige WLS-Extrapolation an Wänden.
* **Algorithmische Inspiration:**
  1. **Anisotrope (vektorielle) Rhie-Chow-Mobilität:**
     $$\mathbf{D}_P = \left(\frac{V_P}{a_{P,x}},\;\frac{V_P}{a_{P,y}},\;\frac{V_P}{a_{P,z}}\right)$$
     und flächennormale Projektion auf Basis der jeweiligen Diagonalen (bzw. bei porösen Medien/Brinkman und gestreckten Zellen kritisch gegen künstliche Dämpfung in Längsrichtung).
  2. **Body-Force-Weighted Rhie-Chow / Druckinterpolation:** Die Differenz $\nabla p - \mathbf{f}_b$ (statt bloß $\nabla p$) wird in den Rhie-Chow-Term eingesetzt:
     $$\dot{m}_f = \rho_f\left(\overline{\mathbf{u}}_f \cdot \mathbf{S}_f - \overline{D}_f \alpha_f\left[(p_N - p_P) - \overline{(\nabla p - \mathbf{f}_b)}_f \cdot \mathbf{d}_{PN} - \mathbf{f}_{b,f}\cdot\mathbf{d}_{PN}\right]\right)$$
     Im hydrostatischen Gleichgewicht ($\nabla p = \mathbf{f}_b$) erzeugt das **exakt null** unphysikalische Störgeschwindigkeiten — direkt relevant für Naturkonvektion (`hotRoom`), MRF/Turbomaschinen und Drallbrenner.
  3. **PRESTO!-Option** (staggerte diskrete Kontinuitäts-Druckprojektion an Flächen für steile Druckgradienten/Zyklone) als wählbares `pressure_interp`-Schema in `Numerics`.
* **Einstiegspunkte:** `coupled_assembly.hpp:203-213, 376, 567-583`, `flow_solver_ex.cpp`.

---

### #7 (P1) — GPU-residenter Solver (Live-GX-Prinzip), `gpu_hybrid_precision` & `gpu_async`-SHM

* **Was die öffentlichen NVIDIA-Benchmarks belegen (`developer.nvidia.com`):**
  * **Bandbreiten-Gesetz:** FVM-CFD ist klar **speicherbandbreitenlimitiert**, nicht FLOP-limitiert. Auf derselben Architektur skaliert die Lösungszeit direkt mit der HBM-Bandbreite: A100 (`2,0 TB/s`) → H100 (`3,35 TB/s`) → H200 (`4,8 TB/s`), was ~`2×` Speedup von A100 auf H200 ergibt. Auf 250 Mio. Zellen (DrivAer) erreichten 8× H200 `34×` vs. 512 CPU-Kerne bzw. `1,9×` vs. 12.288 CPU-Kerne.
  * **Kapazitäts-Faustregel:** ~**1,2 Mio. Zellen pro GB VRAM** für einphasige, segregierte Single-Precision-Läufe (ca. 90 Mio. Zellen auf 80 GB, ~160 Mio. auf 141 GB H200). Für gekoppelte Löser, Zweigleichungs-Turbulenz + Energie und Double Precision steigt der öffentlich berichtete Bedarf entsprechend auf ca. `2–5+ GB` pro Mio. Zellen (abhängig von Tet/Hex/Poly-Flächenzahl).
  * **Multi-Node-Skalierung (2,4–2,5 Mrd. Zellen DrivAer auf TACC Vista GH200):** >`20×` bei 32 GPUs bis `110×` bei 320 GPUs gegenüber 2.048 x86-Kernen (`~6 h` statt `~1 Monat`), mit >`6×` Energieersparnis (`0,32` vs. `0,05` Simulationen/kWh je 1.000 Iterationen) via NVLink-C2C (`900 GB/s`) und `400 Gb/s` InfiniBand RDMA.
* **Unser Ist-Stand:** [`backend/solver/native/include/gpu_linear_solver.hpp`](../backend/solver/native/include/gpu_linear_solver.hpp) entspricht noch dem älteren Offload-Ansatz (Matrix/Vektoren pro Solve über PCIe schieben). Auf kleineren Netzen (< 50k Zellen) und Consumer-Karten mit 1:32 FP64-Drosselung (z. B. GTX 1070 `sm_61`) vernichtet PCIe + FP64 jeden Vorteil.
* **Konkrete Architektur-Übernahme für `CFDSolver`:**
  1. **Volle GPU-Residenz (`Live-GX`-Prinzip):** Mesh-SoA (`owner`, `neighbour`, `cell_faces`, `farea`, `volume`), Feldvektoren, Gradienten, Matrix-Assemblierung und AMG-Hierarchie bleiben zwischen allen äußeren Iterationen dauerhaft im VRAM.
  2. **Hybrid Precision (FP32-Speicher + FP64-Defekt/Reduktion):** Speichere AMG-Ebenen, Krylov-Basis und SpMV in norm-skaliertem `float` (halbiert VRAM-Bandbreite, umgeht 1:32-FP64-Drosselung auf Pascal/Consumer-GPUs!), berechne aber globale Baum-Reduktionen (`dot`/`norm`), Defekt-Residuen `r = b - A*x` und Flussbilanzen in `double` (Iterative Refinement).
  3. **`gpu_async` direkt in unseren `CFDFLD03`-SHM-Ring:** Asynchrone Device-to-Host-Kopien über Pinned-Memory auf einem separaten CUDA-Stream füttern unseren bestehenden Zero-Copy-`ShmFieldRingWriter` (Paket 3.D!), ohne die Rechen-Streams auszubremsen.
* **Einstiegspunkte:** `gpu_linear_solver.hpp`, `backend/solver/native/cuda/`, `results_compare_handlers.py` (`CFDFLD03`).

---

### #8 (P1) — Turbulenz-Evolution: GEKO (6 orthogonale Parameter) & SBES-Stress-Blending

* **Unser Ist-Stand:** [`backend/solver/native/include/turbulence_rans.hpp`](../backend/solver/native/include/turbulence_rans.hpp) und [`backend/solver/native/include/turbulence_les_des.hpp`](../backend/solver/native/include/turbulence_les_des.hpp) bieten bereits eine starke Basis: Menter SST (2003), BSL, Spalart-Shur $f_{r1}$, QCR, All-$y^+$ Kader/Spalding, WALE (Nicoud & Ducros 1999), Vreman (2004), Dynamic Smagorinsky sowie SST-/SA-IDDES.
* **Algorithmische Inspiration:**
  1. **GEKO-Parametrisierung (Menter et al. 2019/2020):** Statt fester SST-Konstanten 6 nahezu orthogonale physikalische Tuning-Parameter über dem $k$-$\omega$-Gerüst anbieten — `CSEP` (Ablösung, Default `1.75`), `CNW` (Wandwärmeübergang, Default `0.5`), `CMIX` (freie Scherschichten), `CJET` (Freistrahlen, Default `0.9`), `CCORNER` (Eckenströmungen) und `CCURV` (Wirbel/Krümmung). **Starker Synergie-Hebel bei uns:** Über unseren vorhandenen `ml_bridge_aixelerator` und den Phase-4-Adjoint können wir ein 3D-Koeffizientenfeld $(\mathrm{CSEP}(\mathbf{x}), \mathrm{CMIX}(\mathbf{x}), \dots)$ direkt datengetrieben optimieren!
  2. **SBES-artiges Stress-Blending:** Unser vorhandener `eval_wale_mu_sgs`-Kernel lässt sich direkt mit einer wandabschirmenden Blending-Funktion $f_{\text{shield}} \in [0, 1]$ koppeln:
     $$\boldsymbol{\tau}_{ij} = f_{\text{shield}}\,\boldsymbol{\tau}_{ij}^{\text{RANS}} + (1 - f_{\text{shield}})\,\boldsymbol{\tau}_{ij}^{\text{WALE}}$$
     Die exakte algebraische Form von Fluents $f_{\text{sbes}}$ ist proprietär — wir setzen stattdessen sauber auf publizierten DDES/IDDES-Schildfunktionen (Shur et al. 2008, bereits in `turbulence_les_des.hpp:88-118` implementiert!) auf und kombinieren sie mit schärferem `WALE`-Übergang im abgelösten Nachlauf.
* **Einstiegspunkte:** `turbulence_rans.hpp` (`eval_k_omega_geko`), `turbulence_les_des.hpp` (`eval_sbes_style_blend`).

---

### #9 (P2) — Konforme Polyeder-Übergangsschicht (Mosaic-Prinzip) & Polyeder-AMR (PUMA-Prinzip)

* **Unser Ist-Stand:** Der `optimization`-Branch liefert beim Mesher bereits sehr starke Qualität (`blade`: `OQ min +0.252`, `Skew max 0.641`, `0` gefaltet; `bl_strategy_c`: `18,76×` schneller).
* **Algorithmische Inspiration:**
  1. **Konforme Polyeder-Übergangszellen (statt Pyramiden/Tets):** Zwischen `Strategy-C`-Prismenlagen an der Wand und Octree-Hexcore im Volumen entstehen hängende Kanten/Knoten. Allgemeine konforme Polyeder-Übergangszellen absorbieren beliebige Facetten-Verzweigungen ohne minderwertige Pyramiden — das senkt Flächenanzahl, RAM-Bedarf und `Non-Ortho` typisch um 20–40 % (entscheidend für Bandbreite nach #7!).
  2. **Fehlerindikator-getriebenes Polyeder-AMR:** In-Situ-Teilung einzelner Polyederzellen entlang steiler Druck-, Mach-, VOF- oder Temperaturgradienten unter Nutzung unserer bereits vorhandenen `MeshErrorMap` und `SuperElements`-Topologie — inkl. automatischem Re-Balancing in `mpi_repartition_crux.hpp`.
* **Einstiegspunkte:** `backend/meshing/native/` (Branch `optimization`), `backend/solver/native/include/mpi_repartition_crux.hpp`.

---

### #10 (P2) — ISAT-Tabellierung für steife Chemie & monitor-gekoppelte Konvergenz-Automatik

* **Unser Ist-Stand:** `chemistry_kinetics.hpp` integriert steife Mechanismen (`ROS3P`/`MPRK22`) pro Zelle in jedem Zeitschritt direkt; [`coupled_solver.cpp:246-253`](../backend/solver/native/src/coupled_solver.cpp#L246-L253) steuert `cfl_pseudo` über eine einfache SER-Regel (`res_prev / steady_res_norm`).
* **Algorithmische Inspiration:**
  1. **ISAT (In-Situ Adaptive Tabulation, Pope 1997):** Speichert $(\phi_0 \mapsto R(\phi_0), \mathbf{A} = \partial R/\partial \phi_0)$ und das *Ellipsoid of Accuracy* (EOA) in einem binären Suchbaum. Liegt ein neuer Zellzustand $\phi_q$ innerhalb eines EOA, genügt eine lineare Matrix-Vektor-Abfrage statt steifer ODE-Integration (typisch 10–100× Speedup bei chemischer Reaktivität).
  2. **Monitor-gekoppelter CFL-/URF-Controller:** Statt allein auf die globale L2-Residuennorm zu hören, koppelt der Controller `cfl_pseudo` und `alpha_HOTR` zusätzlich an Massenbilanzfehler, $T_{\min}/T_{\max}$-Schranken, `NaN`-Freiheit und die Glättung realer Integral-Monitore ($C_d$, $C_l$, $\Delta p_0$).
* **Einstiegspunkte:** `chemistry_kinetics.hpp`, `coupled_solver.cpp:246-253`.

---

## 4. Priorisierte Umsetzungs-Roadmap & Black-Box-Benchmark-Plan

### Sprint A — Sofortiger CPU-Hebel (rein C++20, ~1–2 Tage)
1. **#5a:** `CPRWorkspace` (0 Heap-Allokationen in `TwoStageCPR::apply`) + Multi-Color SGS / Block-ILU(0)-Glätter.
2. **#1a:** Precomputed WLS-Gewichtsvektoren $\mathbf{L}_{i,k}$ in `FvmMeshLayout` & `fvm_operators.hpp` (plus Venkatakrishnan-Limiter für JFNK/Adjoint).
3. **#2:** HOTR ($\alpha_{\text{HOTR}} = 0.25 \to 1.0$) in `coupled_assembly.hpp` und 2nd-Order-Upwind in `flow_solver_ex.cpp`.
4. **#3:** Separate Festkörper-Pseudo-Zeitskala $\Delta\tau_{\text{solid}}$ + Rotations-/Kompressibilitäts-Skala in `coupled_assembly.hpp`.
5. **#4:** Optionale Laplace-Hybrid-Initialisierung vor Iteration 0 über bestehendes `AMG`.

### Sprint B — Mittelfristiger Architektur-Ausbau
6. **#5b:** Flex-Cycle + anisotropes Semi-Coarsening in `amg_precond.hpp`.
7. **#6:** Anisotrope Rhie-Chow-Mobilität $\mathbf{D}_P$ + Body-Force-Weighted Druckkopplung + `PRESTO!`-Option.
8. **#7:** Vollständig GPU-residenter `Live-GX`-Pfad mit `FP32`-Speicher / `FP64`-Defekt + `gpu_async`-Stream direkt in `CFDFLD03`.
9. **#8:** `GEKO`-Parameterisierung (angebunden an `ml_bridge_aixelerator`/Adjoint) + `WALE`-basiertes `SBES`-Style Stress-Blending.
10. **#9–#10:** Konforme Polyeder-Übergänge, Polyeder-AMR, ISAT und monitor-gekoppelter CFL-Controller.

### Legaler Black-Box-Benchmark-Plan (mit laufender lokaler Fluent-Instanz)
Für jedes umgesetzte Sprint-A-Item vergleichen wir rein über Ergebnisse & Laufzeit-Telemetrie (identisches `.msh`/polyMesh, identische BCs, `OMP_NUM_THREADS=8`):
- **Kanalfall / `pitzDaily` (2D/3D Rezirkulation):** Iterationenzahl bis $10^{-6}$, Wall-Clock-Zeit, $U_{\max}$, Ablöselänge.
- **`hotRoom` / Naturkonvektion + CHT:** Abweichung $T_{\max}$, Wärmestrombilanz, Anzahl Iterationen bis Gleichgewicht.
- **Turbinenschaufel / `blade` (MRF + 100:1-BL):** `OQ`, `Skewness`, Peak-MB pro 1 Mio. Zellen, $C_d$/$C_l$/$\Delta p_0$-Parität.

---

## 6. Dateistruktur, Logging, Autosaves & Parametrisierung (`.msh`, `.cas`, `.set`, `.dat`, `.ip`, Design Points)

Neben den reinen Solver-Kernen prägt die Trennung von **Netz**, **Setup**, **Lösungsdaten**, **Feld-Transfer** und **Logging** die Alltagstauglichkeit von Ansys Fluent entscheidend. Moderne Fluent-Versionen nutzen dazu das HDF5-basierte Common Fluids Format (`.h5`), trennen aber logisch fünf klar abgegrenzte Artefakte:

| Fluent-Artefakt | Inhalt & Aufgabe | Vorteil im Workflow | Gegenstück in `CFDSolver` |
|---|---|---|---|
| **`.msh` / `.msh.h5`** | **Nur Netz** (Knoten, Flächen, Zellen, Zonen/Patches, Interfaces) | Einmal vernetzen, beliebig viele Physik-Setups & Design Points teilen | `constant/polyMesh` + `MPHYS002` (`backend/native_rust/mesh_handle.py`, Zero-Copy-`mmap`) |
| **`.cas` / `.cas.h5`** | **Netz + komplettes Setup** (Modelle, Materialien, BCs, Numerik, Report Definitions, Autosave) | Eigenständiges Archiv-/Übergabe-Artefakt | OpenFOAM-Case-Ordner (`backend/core/case_generator.py`) + `project.toml` |
| **`.set`** | **Nur Setup** (Physik, BCs, Numerik, Reports — ohne Netz & ohne Daten) | Template-Übertragung per Patch-Namen auf neue Geometrien / Netze | `setup.export` / `setup.import` (`backend/ipc/run_persistence.py`, TOML `cfdsolver.setup.v1` + SHA-256) |
| **`.dat` / `.dat.h5`** | **Nur Lösungsdaten** (`U`, `p`, `T`, Turbulenzfelder, Massenflüsse, Historie) | Mehrere kompakte Snapshots zu einem Netz ohne Duplikate | `case_dir/<time_dir>/{U,p,T}` + `MPHYS001` (`backend/ipc/async_checkpoint.py`) |
| **`.ip`** *(Interpolation File)* | **Topologie-unabhängige Punktwolke** `(x, y, z, U, p, T, ...)` | Mesh-to-Mesh Warm-Start nach Verfeinerung oder CAD-Änderung | `results.export_ip` / `results.interpolate_fields` (`.ip.npz` + `cKDTree` Exact/IDW/Nearest) |

### 6.1 Dreistufiges Logging & Report Definitions
1. **Transcript (`logs/run.log` ≈ `.trn`):** Chronologisches Laufprotokoll mit Start-Konfiguration, Solver-Modus, Warm-Start-/Autosave-Hinweisen, Warnungen und Abbruch-/Konvergenzgrund.
2. **Persistente Residuen (`logs/residuals.csv`):** Kompakte CSV-Historie (`iter, sim_time, wall_s, res_u, res_p, res_t, courant_max, max_cont_err`) — übersteht Restarts und Crashes und speist direkt das Live-UI-Reload.
3. **Report Definitions (`logs/monitors.csv` ≈ `.out`):** Fortlaufende Ingenieur-Monitore (`p_mean_pa`, `u_max_ms`, `t_max_k`, `t_min_k`, später `Cd`, `Cl`, `dp0`). Über `MonitorConvergenceTracker` (`monitor_stop_window`, `monitor_stop_tol`) kann der Solver zusätzlich automatisch stoppen, sobald alle überwachten Zielgrößen innerhalb eines gleitenden Fensters stabil sind.

### 6.2 Entkoppelte Autosaves & `retain_last_k`-Rotation
Bei statischem Netz wird das Netz (`.msh` / `MPHYS002`) nur **einmal** gespeichert. Der bestehende Non-Blocking-Thread `AsyncCheckpointWriter` (`backend/ipc/async_checkpoint.py`) unterstützt per `retain_last_k` ein automatisches Rolling Window (`checkpoint_step_*.mphys` + konsistent gehaltenes `checkpoint_index.json`), sodass Langläufe nie die SSD füllen.

### 6.3 Design-Point-Parametrisierung (Zero-Copy-Layout)
```text
my_project/
├── project.toml                  # Master-Setup (≈ .set): Physik, Numerik, Reports, Parameter-Schema
├── parameters_table.csv          # Design-Point-Matrix: Inputs | Outputs (KPIs) | Status
├── meshes/
│   └── mesh_<sha256>.mphys       # Inhaltsadressiertes Mesh (≈ .msh.h5), bei fester Geometrie geteilt
└── runs/
    ├── dp0/
    │   ├── overrides.toml        # Nur Input-Delta zu project.toml
    │   ├── case/                 # Generierter Case
    │   ├── checkpoints/          # Rolling Autosaves (retain_last_k) + final.mphys
    │   ├── warmstart.ip.npz      # Punktwolke (≈ .ip) für Warm-Start des nächsten DPs
    │   └── logs/                 # run.log, residuals.csv, monitors.csv
    └── dp1/ ...
```
- **Gleiche Geometrie:** `dp1` teilt `meshes/mesh_<sha256>.mphys` ohne Duplikat und startet warm aus `dp0`.
- **Geänderte Geometrie:** `dp1` vernetzt neu, übernimmt BCs über `setup.import` + `parameter_overrides` und mappt `dp0/warmstart.ip.npz` per KD-Tree/IDW (`warmstart_ip_path`) als Startfeld auf das neue Netz.
- **A/B-Vergleich:** Direkte Auswertung über `results.compute_kpis` und `results.diff_fields` (`exact` oder `nearest_cell_kdtree`).

---

## 7. Öffentliche Quellen & Fachliteratur

1. **NVIDIA Technical Blog (20. Dez. 2024):** *Taking Computational Fluid Dynamics to the Next Level with the NVIDIA H200 Tensor Core GPU* — https://developer.nvidia.com/blog/taking-computational-fluid-dynamics-to-the-next-level-with-the-nvidia-h200-tensor-core-gpu/
2. **NVIDIA Technical Blog (21. Nov. 2024):** *Advancing Ansys Workloads with NVIDIA Grace and NVIDIA Grace Hopper* — https://developer.nvidia.com/blog/advancing-ansys-workloads-with-nvidia-grace-and-nvidia-grace-hopper/
3. **NVIDIA Technical Blog (26. Mai 2022):** *Computational Fluid Dynamics Revolution Driven by GPU Acceleration* — https://developer.nvidia.com/blog/computational-fluid-dynamics-revolution-driven-by-gpu-acceleration/
4. **Rhie, C. M. & Chow, W. L. (1983):** *Numerical Study of the Turbulent Flow Past an Airfoil with Trailing Edge Separation*, AIAA Journal 21(11), 1525–1532.
5. **Hutchinson, B. R. & Raithby, G. D. (1986):** *A Multigrid Method Based on the Additive Correction Strategy*, Numerical Heat Transfer 9(5), 511–537.
6. **Venkatakrishnan, V. (1995):** *Convergence to Steady State Solutions of the Euler Equations on Unstructured Grids with Limiters*, J. Comput. Phys. 118(1), 120–130.
7. **Pope, S. B. (1997):** *Computationally Efficient Implementation of Combustion Chemistry Using In Situ Adaptive Tabulation (ISAT)*, Combustion Theory and Modelling 1(1), 41–63.
8. **Nicoud, F. & Ducros, F. (1999):** *Subgrid-Scale Stress Modelling Based on the Square of the Velocity Gradient Tensor (WALE)*, Flow, Turbulence and Combustion 62, 183–200.
9. **Menter, F. R., Kuntz, M. & Langtry, R. (2003):** *Ten Years of Industrial Experience with the SST Turbulence Model*, Turbulence, Heat and Mass Transfer 4.
10. **Shur, M. L., Spalart, P. R., Strelets, M. Kh. & Travin, A. K. (2008):** *A Hybrid RANS-LES Approach with Delayed-DES and Wall-Modelled LES Capabilities (IDDES)*, Int. J. Heat and Fluid Flow 29(6), 1638–1649.
11. **Menter, F. R., Lechner, R. & Matyushenko, A. (2019/2020):** *Best Practice: Generalized $k$-$\omega$ Two-Equation Turbulence Model in ANSYS CFD (GEKO)*, ANSYS Technical Report (öffentlich publiziert).
12. **Öffentlich referenzierte Konzepte des Ansys Fluent Theory Guide:** *Pressure-Based Coupled Solver*, *Pseudo-Transient Formulation*, *High-Order Term Relaxation (HOTR)*, *Warped-Face Gradient Correction (WFGC)*, *AMG Flexible Cycle*, *Hybrid Initialization*, *Enhanced Wall Treatment*.
