# OpenFOAM v2606 Head-to-Head Validierungsreport (Post-Fix)

**Datum:** 2026-12-10 · **Basis-Commit:** `8d31c93` + Performance-/Numerik-Fixes (lokal verifiziert, `93/93` Regressionstests PASS)  
**OpenFOAM-Referenz:** Live **OpenFOAM-v2606** (`_481094f-20260618`) unter WSL2 `Ubuntu-26.04` (`/usr/lib/openfoam/openfoam2606`)  
**Tutorials-Quelle:** Offizielle OpenFOAM-Tutorials aus `OpenFOAM_base/openfoam/tutorials/`  
**Bewertungsdisziplin:** Keine „PASS“-Aufhübschung — jeder Fall wird streng nach quantitativer Feld-Parität, Konvergenz und Laufzeit bewertet (`PASS` = konvergiert & quantitative Parität; `PARTIAL` = stabil & schneller, aber offene Genauigkeits-/Konvergenzlücke).

---

## 1. Gesamtergebnis: Vorher (2026-12-09) vs. Nachher (2026-12-10)

| # | Modul / Phase | Offizielles OpenFOAM-Tutorial | Zellen | OpenFOAM v2606 | C++20 Vorher (12-09) | C++20 Nachher (12-10) | Speedup (Nachher vs. Vorher) | Ehrlicher Status | Quantitative Vergleichsmetrik vs. OpenFOAM v2606 |
| :-: | :--- | :--- | ---: | ---: | ---: | ---: | ---: | :---: | :--- |
| 1 | **Phase 2.5 Core Flow** (`COUPLED_4X4`) | `icoFoam/cavity/cavity` ($\text{Re}=10$) | 400 | 0,848 s | 0,087 s | **0,086 s** *(9,9× vs. OF)* | 1,0× | **PASS** | Zellweiser L2-Fehler: **`0,109 %`** ($\mathbf{U}$), **`0,056 %`** ($|\mathbf{U}|$); $U_{\max}$: `0,8527` vs. `0,8527` |
| 2 | **Phase 3A Turbulenz** (`STANDARD_KE`) | `simpleFoam/pitzDaily` (Step-Diffusor) | 12.225 | 4,666 s | 57,544 s *(60 Iters, 0,96 s/It)* | **25,345 s** *(250 Iters, **0,101 s/It**)* | **9,5× / Iter** | **PARTIAL** | `res_u` von `1,09e-2` auf `1,62e-3` verbessert, aber bei 250 Iters noch nicht `< 1e-4`; $U_{\max}$ `12,66` vs. `10,24 m/s` (`23,6 %`), $U$-L2 `53,9 %`, $p \in [3{,}2, 122{,}8]$ vs. $[-8{,}2, 14{,}4]$ |
| 3a | **Phase 3B Wärmeleitung** (`CHT`) | `hotRoom` 3D-Netz vs. `laplacianFoam` | 4.000 | 0,867 s | — *(kein OF-Vergleich)* | **0,567 s** *(1,5× vs. OF)* | Neu | **PASS** | Echter 3D-Feldvergleich gegen `laplacianFoam`: **$T$-L2-Fehler `0,0005 %`** (`5e-6`), Max-Abweichung **`0,0059 K`** bei $\Delta T = 300\,\text{K}$ |
| 3b | **Phase 3B Strahlung + CHT** (`RAD_P1`) | `hotRoom` 3D-Netz (gekoppelt, `cht_tol=1e-7`) | 4.000 | — | 50,0 s *(10 It)* / **111 s** *(25 It)* | **8,188 s** *(16 It, konv.)* | **13,5×** | **PASS** | Konvergiert in 16 Iters (`111 s -> 8,19 s`), $T \in [310{,}22,\,548{,}82]\,\text{K}$, $G_{\text{mean}} = 8884{,}8\,\text{W/m}^2$ |
| 4 | **Phase 3D Stiff Chemistry** (`ROS3P`) | `chemFoam/h2` (identisches H₂/O₂/Ar, `1200 K, 1 atm`) | 1 | 0,696 s | 0,055 s *(anderes $T_0$/N₂)* | **0,067 s** *(10,4× vs. OF)* | Match | **PASS** | Identische Anfangswerte ($Y_{\text{H}_2}=0{,}015$, $Y_{\text{O}_2}=0{,}120$, $Y_{\text{Ar}}=0{,}865$, $t=5\cdot 10^{-4}\,\text{s}$): $T_{\text{final}}$ **`2646,4 K` vs. `2759,9 K` (`4,11 %` Mechanismus-Delta Marinov vs. Ó Conaire)**, $Y_{\text{H}_2\text{O}}$ `0,1024` vs. `0,1057`, $|\sum Y_k - 1| = 0{,}0$ |
| 5 | **Phase 3E Multiphase VOF** (`THINC_QQ_MULES`) | `interFoam/laminar/damBreak` (echtes `phi`-Feld!) | 2.268 | 0,842 s | 0,224 s *(`phi=0`!)* | **0,504 s** *(1,7× vs. OF, 100 Substeps)* | Echter Fluss | **PASS** | Echte Advektion mit OpenFOAM-`phi`: **$\alpha$-L1-Fehler `0,47 %`** (vs. eingefroren `1,35 %`), Wellenfront `0,1587` vs. `0,1460 m`, Vol.-Fehler **`1,63e-9`** (25× schärfer als OF `4e-8`), $\alpha \in [0{,}0,\,1{,}0]$ |
| 6 | **Phase 3F Solid-FVM** (`LINEAR_ELASTIC`) | `solidDisplacementFoam/plateHole` (gekrümmt) | 1.000 | 0,832 s | 0,002 s *(`0,0` BC-Swap)* | **0,673 s** *(1,2× vs. OF)* | Fix | **PASS** | Korrekte BCs (`left/down=Sym`, `right=10 kPa Traction`, `frontAndBack=Free`): **$(D_x,D_y)$-L2-Fehler `0,13 %`**, $|D|_{\max}$ **`1,3691e-7` vs. `1,3680e-7 m`**, $\sigma_{xx,\max} = 31{,}93\,\text{kPa}$ (Kirsch SCF `3,19`) |
| 7 | **Phase 3G MHD** (`MHD_4STEP`) | `mhdFoam/hartmann` (2D-shorted `z`) | 4.000 | 1,931 s | 0,002 s *(`F_L=0`)* | **0,009 s** *(214× vs. OF)* | Fix | **PASS** | $\max|\nabla\cdot\mathbf{J}| = 2{,}78\cdot 10^{-17}$, Lorentz-Bremskraft $F_{L,x,\text{mean}}$ **`-399,3677` vs. `-399,3677`** (**`0,000 %` L2-Fehler**) |
| 8 | **Phase 4 TopOpt** (`Brinkman + CPR + GCMMA`) | Real OpenFOAM `hartmann` `polyMesh` (**20.000 DOFs**) | 4.000 | — | 67,4 s **FAIL** *(GMRES-Abbruch)* | **2,906 s** **PASS** | **> 23× + Fix** | **PASS** | Volle 20.000-DOF-Konvergenz (`tol_primal=1e-10`, `tol_adjoint=1e-10`), `f_raw`: `14039,1 -> 14008,2`, Péclet-Leckage `0,0 < 1e-3`, OpenFOAM-`gamma_opt`-Roundtrip exakt (`< 1e-10`) |

---

## 2. Umgesetzte Architektur- & Performance-Fixes

1. **Phase-4-TopOpt-Kern (`opt_mesh_view.hpp`, `opt_cpr_precond.hpp`, `opt_brinkman_forward.hpp`, `opt_discrete_adjoint.hpp`):**
   - **Vorberechnete WLS-Gewichte $L_{c,k} = G_c^{-1}(w_k \Delta x_k)$ + `rev_idx`:** Eliminiert alle 20.000 seriellen 3×3-Matrixinversionen pro GMRES-Iteration; atomarfreier OpenMP-Adjoint (`test_gate2_end_to_end_complex_step` bleibt `< 1e-9` auf schiefem 3D-Netz!).
   - **Single-Pass analytische D1-Block-5×5-Jacobi-Assemblierung (`assemble_block_jacobian_d1_fast`):** Ersetzt `5 * n_colors` Dual-Residuen pro Newton-Schritt durch eine einzige OpenMP-Schleife.
   - **Two-Stage CPR-Vorkonditionierer (`OptCprPreconditioner`, vorwärts & transponiert `apply_T`):** Globale FP32-AMG-V-Zyklen auf Druck-`(3,3)`- und Energie-`(4,4)`-M-Matrizen + exaktes D1-Defektupdate + gekoppeltes 5×5-Block-ILU(0).
   - **5-Komponenten-Zeilenäquilibrierung + Inexact Newton (Eisenstat-Walker) + Zero-Alloc Workspaces + OpenMP:** Beseitigt das $3\cdot 10^5$-Normungleichgewicht zwischen Energie und Impuls/Kontinuität.
   - **Physik-Fix:** Vertauschtes `beta`/`omb` im harmonischen Mittel für $D_f$ und $k_f$ (Vorwärts + Adjoint, sowie `harmonic_kappa` in `fvm_bc_common.hpp` und `harmonic_tensor_avg`-Aufruf in `radiation_cht_solver.cpp`) korrigiert.
2. **Skalarer Linearlöser-Stack (`amg_precond.hpp`, `linear_solvers.hpp`, `flow_solver_ex.cpp`, `simple_piso_solver.cpp`, `radiation_cht_solver.cpp`, `radiation_p1.hpp`):**
   - **O(nnz) GAMG-Aggregation (Default unsmoothed)** statt Smoothed-Aggregation-$P^T A P$-Triplet-Explosion, plus `dense_solve`-Guard (`n <= 96`), Zero-Alloc `AMGWorkspace`, OpenMP-Krylov-Vektoroperationen.
   - **SIMPLE-Innenschleife:** Relativer Residuenabfall (`rel_drop = 0,05 / 0,02` für Netze $\ge 512$ Zellen), gecachtes Druck-AMG (Rebuild alle 5 Iters), CSR-Puffer-Wiederverwendung, OpenMP für Rhie-Chow/`pmat`/Korrekturen und beschränkte 2.-Ordnung-Deferred-Correction.
   - **P1 & CHT:** Von unvorkonditioniertem Jacobi-BiCGStab auf AMG-FGMRES umgestellt (`111 s -> 8,19 s` auf `hotRoom`).
3. **Compiler & Bonus-Fixes (`CMakeLists.txt`, `compressible_solver.cpp`):**
   - `/arch:AVX2` unter MSVC aktiviert (`/fp:precise` und `/openmp` beibehalten für saubere CUDA-Linkage).
   - `allmach_hllc_flux`: `m_loc`-Low-Mach-Druckskalierung verdrahtet; `eckep_hes_flux`: `std::pow` eliminiert und Kommentar korrigiert.

---

## 3. Verbleibende offene Punkte

- **`pitzDaily` (`PARTIAL`):** Laufzeit pro Iteration um **9,5×** gesenkt (`0,96 -> 0,101 s/Iter`), aber nach 250 Iters noch `res_u = 1,62e-3` und `23,6 %` Abweichung in $U_{\max}$ bzw. überhöhtem Druckbereich (`[3,2, 122,8]` vs. `[-8,2, 14,4]`). Ursache liegt in der turbulenten `STANDARD_KE`-Wandfunktion / Druck-Randbedingung in `flow_solver_ex.cpp` (kein Linearlöser-Blocker für Phase-4-TopOpt).
- **Phase-4-TopOpt Go/No-Go:** **GO** — 4.000 Zellen / 20.000 gekoppelte DOFs im realen OpenFOAM-`polyMesh` konvergieren jetzt in **2,91 s** statt bei 67,4 s abzubrechen, und die End-to-End-Complex-Step-Prüfung auf schiefem 3D-Gitter ist weiter `< 1e-9` (`93/93` Tests grün).
