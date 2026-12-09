# CFDSolver — Master Architecture & Engineering Blueprint
> **Leitdokument für alle Entwicklungs-, Backend-, Frontend- und Validierungs-Instanzen**  
> **Paradigma:** *Eigenständige, In-Memory „Optimization-First“ Multiphysics Engine (**Google-Style C++20/OpenMP + CUDA**, **Rust** für `.mphys`/`CFDFLD03` Zero-Copy-I/O & `wgpu + egui`-Cockpit, **Python** für Orchestrierung/IPC/CAD) mit OpenFOAM als mathematischer Blaupause & Validierungs-Referenz sowie Quantum-Ready Erweiterungsschicht.*  
> **Wissenschaftliche Referenzbasis:** Siehe **[resources/papers/literature_survey_2026.md](file:///G:/Datein/Projects/CFDSolver/resources/papers/literature_survey_2026.md)**.

---

## 1. Strategisches Grundprinzip: Eigenständiger Solver statt OpenFOAM-Korsett

Dieses Projekt baut **keinen** bloßen Wrapper um OpenFOAM, sondern einen **eigenständigen, hochperformanten Multiphysics- und Optimierungs-Solver**.

### Warum OpenFOAM nur als Orientierung („Spickzettel“) dient:
1. **Kein Dateisystem-Flaschenhals (Zero-Disk In-Memory Loop):**  
   OpenFOAM erzwingt für jeden Lauf Dateisystem-Operationen (`0/`, `constant/`, `system/`). Bei **Particle Swarm Optimization (PSO)**, **MIGA** oder **Monte-Carlo-Simulationen** mit tausenden Varianten vernichtet dieser I/O-Overhead die Performance. Unsere Engine hält Gitter, Felder und Matrizen **permanent im RAM**.
2. **Volle Differenzierbarkeit für SIMP, Level-Set, FOSM & Gradient Descent:**  
   Für Topologieoptimierung (**SIMP / RAMP / Level-Set**), **Robust Design Optimization (FOSM)** und **Gradient Descent** (über Millionen Zellen) werden exakte Ableitungen ($\frac{\partial J}{\partial \gamma_i}$) mittels *Adjoint-Methoden*, *Implicit Function Theorem* und *Automatic Differentiation (AD)* benötigt. OpenFOAMs tief verschachtelte C++-Makros verhindern dies. Unsere flachen, graph-vektorisierten C++20/CUDA-Rechenkerne sind von Grund auf **100 % AD- und Adjoint-kompatibel**.
3. **Rolle von `OpenFOAM_base/openfoam/` & externen Referenzen (`resources/reference_spickzettel/`):**
   * **Zero-Dependency / Eigener Code statt Bibliotheks-Flickenteppich:**  
     Wir binden **keine** schweren, fremden Black-Box-Bibliotheken ein, die eigene Speicherformate erzwingen oder die automatische Differenzierbarkeit (Adjoint/AD) unterbrechen. Stattdessen nutzen wir `OpenFOAM_base` (insbesondere `src/fused/` und `src/optimisation/adjointOptimisation/`) sowie die Algorithmen aus `SU2`, `SPHinXsys` und `AMGCL` als **reinen Spickzettel ([`resources/reference_spickzettel/INDEX.md`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/INDEX.md))** und übersetzen die besten mathematischen Kerne direkt und makrolos in unser eigenes, einheitliches C++20/CUDA/Rust-Datenlayout.
   * **Entwicklung in vertikalen Scheiben (Vertical Slicing):**  
     Statt monatelang horizontal 12 ungetestete Module auf Vorrat zu schreiben, wird jede Baustufe als **komplett durchgängige, lauffähige Scheibe** (Geometrie/Octree-Cut-Cell-Mesh $\rightarrow$ C++20/CUDA Graph-FVM-Kern $\rightarrow$ Adjoint/SIMP $\rightarrow$ Live-Cockpit & Benchmark gegen `OpenFOAM_base`) gebaut.
   * **Kreuzvalidierungs-Referenz (ASME V&V 20):** Goldstandard-Vergleichslöser (analog zum Drop-in-Validierungsprinzip aus [`Meshing_FVM_DiFVM_2603.15920v1.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/Meshing_FVM_DiFVM_2603.15920v1.pdf)), um zu beweisen, dass unsere eigene Engine physikalisch identische Ergebnisse liefert – aber um Größenordnungen schneller optimiert.

---

## 2. System-Architektur (5-Schichten-Modell inkl. Quantum-Ready Horizon)

```mermaid
flowchart TD
    subgraph UI["Schicht 1: Natives 3D-Cockpit (Rust wgpu + egui, geplant) & IPC (backend/ipc)"]
        Viewport["wgpu Reverse-Z 60-FPS Viewport<br/>(Felder, Schnitte, Stromlinien, Surface-LIC, Live-Topologie γ & Level-Set ψ)"]
        ModelPanel["Deklaratives ModuleSpec Physics & Optimization Control Panel"]
    end

    subgraph Opt["Schicht 2: Optimization & Stochastic Engine (backend/optimization)"]
        SIMP["SIMP / RAMP & Level-Set Topologieoptimierung<br/>(FVM-Helmholtz-Filter, Heaviside, KS-Aggregation, GCMMA)"]
        Grad["Diskreter IFT-Adjoint, STEP-NURBS & FOSM Robust Opt<br/>(Rhie-Chow dD_f/dγ, Binomial-Revolve, Farin G1/C2)"]
        Swarm["PSO, MIGA & Downhill Simplex<br/>(Parallele In-Memory Batch-Evaluation mit Warm-Start)"]
    end

    subgraph HPC["Schicht 3: Eigenständiger HPC Multiphysics Core (In-Memory)"]
        RustCore["Rust I/O, OS-SHM v3 & Streaming Engine (backend/native_rust/foam_fast_io)<br/>(memmap2, MPHYS002, CFDFLD03 Crash-Safe SPMC-Ring, Zero-Copy FFI)"]
        CppCore["Google-Style C++20/OpenMP Graph-FVM & Mesher Backbone<br/>(backend/meshing/native & backend/solver/native, 4-Quadranten-SoA, Phasen 3A–3G)"]
        CudaCore["CUDA 12.9 GPU-Kerne (backend/solver/native/cuda)<br/>(GPU-FGMRES/ISAI0/X-MCGS, GMRES-IR FP32/FP64, BVH/fvDOM/P1/CHT)"]

        RustCore <== "Zero-Copy C-ABI (17 Structs)" ==> CppCore
        CppCore <== "In-Memory SoA-Spans" ==> CudaCore
    end

    subgraph QPU["Schicht 4 (Future Horizon): Quantum-Ready Co-Processor Layer"]
        QLin["VQLS / HHL Quantum Linear Solver<br/>(Google Willow / Fault-Tolerant QPUs für Druck-Poisson)"]
        QOpt["QUBO / QAOA Binary Topology & VQE Kinetics<br/>(IBM Nighthawk / Heron Hybrid QPUs)"]
        QFluid["Madelung / Hydrodynamic Schrödinger & QLBM<br/>(Microsoft Majorana 1 Topological QPU Scaling)"]
    end

    subgraph Ref["Schicht 5: OpenFOAM_base & CAD Ingestion"]
        CAD["CAD & Geometry Engine (backend/geometry)<br/>(STEP AP203/214/242, STL, OBJ, NX .prt)"]
        OF["OpenFOAM_base/openfoam<br/>(Mathematik-Spickzettel & ASME V&V Referenz)"]
    end

    UI <== "Binary Stream / WebSockets" ==> RustCore
    Opt <== "Direkte RAM-Zeiger (Warm-Start)" ==> HPC
    HPC -. "CSR/QUBO Matrix Dispatch" .-> QPU
    CAD --> RustCore
    OF -. "Gleichungs-Referenz & Benchmark" .-> HPC
```

---

## 3. Verbindliche Sprach-Aufteilung & Algorithmische Kern-Patterns

Als Sprach-Referenz dienen die Richtlinien aus [`resources/papers/ProgrammingLanguage/`](file:///G:/Datein/Projects/CFDSolver/resources/papers/ProgrammingLanguage) sowie die Fachpublikationen in [`resources/papers/`](file:///G:/Datein/Projects/CFDSolver/resources/papers):

### A. C++20/OpenMP & CUDA — Mesher, Graph-FVM, Multiphysik & Adjoint (`backend/meshing/native/`, `backend/solver/native/`)
* **Verbindlicher Standard:** **Google C++ Style Guide** (kombiniert mit modernem C++20/OpenMP und CUDA 12.9).
* **Architektur-Regeln:**
  * **Klare Einfachheit statt Makro-Magie:** Keine kryptischen OpenFOAM-Makros, keine tiefen Vererbungsbäume, keine versteckten Operator-Überladungen, die heimlich Speicher auf dem Heap allokieren.
  * **Statischer Graph-FVM Aufbau (nach *DiFVM*, [`Meshing_FVM_DiFVM_2603.15920v1.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/Meshing_FVM_DiFVM_2603.15920v1.pdf)):**
    * Unstrukturierte Polyeder-/Hexaeder-/Tetraeder-Gitter werden beim Initialisieren in statische, 64-Byte-ausgerichtete *Structure of Arrays (SoA)* Graphen-Arrays überführt: `owner`, `neighbour` $\in \mathbb{Z}^{|\mathcal{E}|}$, Flächenvektoren $\mathbf{S}_f$, Flächenzentren $\mathbf{x}_f$, orthogonale Zerlegung $\boldsymbol{\Delta}_f = \frac{|\mathbf{S}_f|}{|\hat{\mathbf{S}}_f \cdot \hat{\mathbf{d}}_{ij}|}\hat{\mathbf{d}}_{ij}$ und nicht-orthogonale Korrekturvektoren $\mathbf{k}_f = \mathbf{S}_f - \boldsymbol{\Delta}_f$.
    * Alle FVM-Operatoren (Konvektion mit *Deferred Correction* SOU/QUICK, Diffusion mit *Over-Relaxed Correction*, Rhie-Chow-Interpolation und 3-Layer PISO-Projektion) arbeiten als **zweischrittige Gather-Compute-Scatter-Operationen** über die Kantenliste $\mathcal{E}$ und Knotenliste $\mathcal{V}$.
  * **Vorberechnete Geometrische Fehlerkompensations- & Stabilisierungs-Map (`MeshErrorMap` nach dem CMS/Koordinatenmessmaschinen-Prinzip):**
    * Analog zur volumetrischen Fehlerkompensation bei Koordinatenmessmaschinen (CMS/CMM) vermisst der Mesher einmalig alle geometrischen Abweichungen (Nicht-Orthogonalität $\theta_f$, Skewness-Versatzvektor $\mathbf{m}_f^{\text{skew}}$, Volumen-Sprungverhältnisse und Cut-Cell-Qualität) und exportiert eine statische **`MeshErrorMap`** direkt in die SoA-Arrays (`0 ms` Laufzeit-Overhead im Solver):
      1. **Geometrische Skewness- & Nicht-Orthogonalitäts-Kompensation:** Vorberechnete Differenzvektoren $\mathbf{m}_f^{\text{skew}}$ korrigieren den Versatz zwischen Verbindungsgerade $\mathbf{x}_i \to \mathbf{x}_j$ und Flächenzentrum $\mathbf{x}_f$ ($\phi_f^{\text{comp}} = \phi_f^{\text{interp}} + \beta_f (\nabla \phi)_f \cdot \mathbf{m}_f^{\text{skew}}$), während der Over-Relaxed-Korrekturvektor $\mathbf{k}_f^{\text{comp}}$ ab kritischen Winkeln ($\theta_f > 65^\circ$) glatt per $\tanh$-Dämpfung begrenzt wird.
      2. **Chirurgisches Upwind-Blending ($\beta_f \in [0, 1]$ pro Fläche):** In der *Deferred-Correction*-Flussbilanz skaliert der Qualitätsfaktor $\beta_f$ den Term höherer Ordnung verzweigungsfrei: $\dot{m}_f \phi_f = \dot{m}_f \phi_f^U + \beta_f \dot{m}_f (\phi_f^{HO} - \phi_f^U)$. Gute Zellen ($\beta_f = 1$) rechnen mit voller Schärfe 2. Ordnung, während stark verzerrte Einzelzellen ($\beta_f \to 0$) sanft auf stabiles 1.-Ordnung-Upwind gedämpft werden.
      3. **Zellweises Multiphysics-Schutzschild ($\omega_i \in (0, 1]$ pro Zelle):** Verstärkt in geometrisch kritischen Cut-Cell-/Spaltzellen lokal die Matrix-Hauptdiagonale ($a_i^P \leftarrow a_i^P / \omega_i$) und dämpft steife Quellterme (Chemie/Phasenwechsel), um Divergenz und Adjoint-Instabilitäten auszuschließen.
  * **Adaptive SPH-FVM Kopplung für extreme Grenzflächen (nach *Wang et al.* [`MeshingFVM_SPH_2312.03542v1.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/MeshingFVM_SPH_2312.03542v1.pdf) & *Zhang et al.* [`MeshingPaperBubble1-s2.0-S030193222500134X-main.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/MeshingPaperBubble1-s2.0-S030193222500134X-main.pdf)):**
    * Für heftige Mehrphasen-Phänomene (Kavitationsblasen-Kollaps, Strahlaufbruch, Schmelzbad-Ablation) unterstützt der Kern eine mitwandernde SPH-Partikelzone ($P_{com}, P_{trn}, P_{imt}$), die über das **OPMIS-Schema** (Renormierungsmatrix $\mathbf{B}_i$ + lineare Gradientenrekonstruktion) und die **Nullte-Ordnung-Randkonsistenz** ($\mathbf{A}_{iS}^{ESPH} = -\sum_P V_P \nabla W_{iP}$) verlustfrei in das äußere FVM-Gitter ($M_{slp}, M_{imt}, M_{com}$) eingebettet wird.

### B. CUDA 12.9 & Python-Orchestrierung (`backend/solver/native/cuda/`, `backend/solver/`, `backend/ipc/`, `backend/optimization/`)
* **Verbindliche Standards:** **Google C++ Style Guide** (CUDA/C++20) & **Google Python Style Guide** (Python 3.14 Orchestrierung, IPC & Tests).
* **Aufgaben:**
  * **CUDA-Rechenkerne (`cuda/`):** 4-Quadranten-FVM-Kerne, GPU-FGMRES + `Q6_NEWTON`/`ISAI(0)`/`X-MCGS` Vorkonditionierer, Mixed-Precision `GMRES-IR` (FP32 innen / FP64 außen) sowie GPU-Strahlung/BVH (`fvDOM`, `P1`, `CHT`).
  * **Python-Orchestrierung & IPC (`backend/solver/`, `backend/ipc/`):** Typsichere C-ABI-Treiber (`abi/cfd_abi.toml`, 17 laufzeitgeprüfte Structs), `MultiphysicsOrchestrator` inkl. Port-Hamiltonian-Dirac-SI/Passivitäts-Auditor, JSON-RPC-2.0-NDJSON-Service (`physics.capabilities`, `solver.run_multiphysics`, `solver.start`) und Optimierungs-Treiber (`backend/optimization/`).

### C. Rust — I/O, OS-SHM v3, Speichermanagement & geplantes `wgpu + egui`-Cockpit (`backend/native_rust/foam_fast_io/`)
* **Verbindlicher Standard:** **Rust API Guidelines** ([`Rust API Guidelines.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/ProgrammingLanguage/Rust/Rust%20API%20Guidelines.pdf)).
* **Architektur-Regeln:**
  * Kompilierung als C-kompatible Shared Library (`cdylib` mit `#[no_mangle] pub extern "C"` und `catch_unwind` / `panic="unwind"`).
  * Strikte Trennung von sicherem Rust-Code und minimalen `unsafe`-FFI-Blöcken an der C++-Grenze.
* **Aufgaben:**
  * **High-Speed File I/O:** Memory-Mapped Lesen und Schreiben (`memmap2`, `MPHYS002`-Chunks) sowie **Drop-in OpenFOAM `constant/polyMesh/` & `0/` Import/Export** für direkte Kreuzvalidierung.
  * **Crash-Safe OS-SHM v3 (`CFDFLD03`):** Lock-freier SPMC-Triple-Buffer-Ring mit Reader-Leases und Live-Streaming an das geplante native Rust `wgpu + egui`-Cockpit.
  * **Parallel Batch Runner:** Multithreaded Ausführung (`rayon`) für **PSO**, **MIGA** und **Monte-Carlo**-Simulationen.

---

## 4. „Optimization-First“ Design: SIMP, Level-Set, FOSM, Adjoint & Schwarm-Verfahren

Damit der Solver bei Optimierungsaufgaben niemals umgebaut werden muss, gelten für **alle** Physik-Module von Anfang an folgende Designgesetze (basiert auf [`thesis_Elisabetta_Chimisso.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/thesis_Elisabetta_Chimisso.pdf), [`ArbitraryFunctionOptimization_s00158-023-03540-w.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/ArbitraryFunctionOptimization_s00158-023-03540-w.pdf), [`Optimization_LevelSetMethod_AIAA-2010-2842-327.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/Optimization_LevelSetMethod_AIAA-2010-2842-327.pdf) und [`optimization-curved-fir-tree-turbine-15.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/optimization-curved-fir-tree-turbine-15.pdf)):

### 1. Eingebautes SIMP/RAMP-Designfeld $\gamma_i \in [0, 1]$ + Heaviside-Filter + Level-Set $\psi_i$
Jede Zelle $i$ besitzt neben Druck $p$, Geschwindigkeit $\mathbf{u}$ und Temperatur $T$ standardmäßig die kontinuierliche Designvariable $\gamma_i \in [0, 1]$ (*Pseudo-Dichte*):
* $\gamma_i = 1$: Reines Fluid (ungehinderte Strömung).
* $\gamma_i = 0$: Reiner Festkörper (Wand / Struktur).
* **Filter- & Projektionskette gegen Schachbrettmuster & Graustufen:**
  $$\gamma_i \xrightarrow{\text{Helmholtz/Nachbarschaftsfilter}} \tilde{\gamma}_i \xrightarrow{\text{Heaviside-Projektion}} \bar{\gamma}_i = \frac{\tanh(\beta \eta) + \tanh(\beta(\tilde{\gamma}_i - \eta))}{\tanh(\beta \eta) + \tanh(\beta(1 - \eta))}$$
* **Brinkman-Penalisierung & RAMP-Interpolation (nicht-verschwindende Ableitung bei $\bar{\gamma}_i = 0$):**
  $$\rho (\mathbf{u} \cdot \nabla)\mathbf{u} = -\nabla p + \nabla \cdot (\mu \nabla \mathbf{u}) - \alpha(\bar{\gamma}_i)\,\mathbf{u}, \quad \alpha(\bar{\gamma}_i) = \alpha_{\max} \frac{q (1 - \bar{\gamma}_i)}{q + \bar{\gamma}_i}$$
  $$\lambda(\bar{\gamma}_i) = \lambda_{\min} + (\lambda_0 - \lambda_{\min}) \frac{\bar{\gamma}_i}{1 + p(1 - \bar{\gamma}_i)}$$
* **Optionale Level-Set-Konturschärfung (nach *James & Martins*):**
  Über eine auf dem Gitter definierte Level-Set-Funktion $\psi(\mathbf{x})$ (Hamilton-Jacobi-Update $\frac{\partial_T \psi}{\partial t} + V_T |\nabla_T \psi| = 0$ mittels Jacobi-Transformation $\mathbf{J}(\xi,\eta,\zeta)$ und Fast-Sweeping Eikonal-Reinitialisierung $|\nabla \psi| = 1$) lassen sich optimierte SIMP-Topologien ohne Neuvernetzung in glatte, fertigungsgerechte CAD-Oberflächen ($\psi = 0$) überführen.

### 2. Einheitlicher `OptEvalResult`-Vertrag, FVM-Helmholtz-Adjoint & Warm-Start-Schutz
* **Einheitliche 3-Schichten-Schnittstelle (`backend/optimization/`):** Jeder Optimierer sieht nur einen flachen Designvektor $\mathbf{x} \in [\mathbf{x}_{\min}, \mathbf{x}_{\max}]^n$ und `OptEvalResult { f, g, df_dx, dg_dx, solver_converged }`. Dahinter trennen sich strikt: (1) `DesignMapping` (inkl. exakt transponiertem Pullback $(\partial\text{Map}/\partial\mathbf{x})^T\mathbf{v}$), (2) `MultiphysicsEvaluator` (Vorwärtslauf + optionaler IFT-Adjoint inkl. Rhie-Chow-Mobilität $\partial D_f/\partial\gamma_i$) und (3) `OptimizerDriver` (GCMMA Svanberg 2002, L-BFGS-B/SLSQP, PSO/MIGA, Continuation-Controller).
* **Exakte Volumengewichtung im FVM-Helmholtz-Adjoint:** Für $(\mathbf{M}+r^2\mathbf{K})\tilde{\boldsymbol{\gamma}} = \mathbf{M}\boldsymbol{\gamma}$ ($\mathbf{M}=\operatorname{diag}(V_i)$) löst der Rückwärtspass strikt das diskrete Transponierte $(\mathbf{M}+r^2\mathbf{K}^T)\boldsymbol{\lambda}_{\tilde{\gamma}} = \partial J/\partial\tilde{\boldsymbol{\gamma}}$ und $\partial J/\partial\boldsymbol{\gamma} = \mathbf{M}\boldsymbol{\lambda}_{\tilde{\gamma}}$.
* **Schutz vor Warm-Start-Vergiftung im RAM:** Trennung in `accepted_state` (zuletzt akzeptierter Schritt) und `trial_state` (Testschritt); bei `solver_converged == false` wird `trial_state` verworfen und der nächste gedämpfte Schritt startet von `accepted_state`.
* **Impliziter Adjoint, Binomial-Revolve & KS-Aggregation:**
  * Diskreter IFT-Adjoint $\mathcal{J}^T\boldsymbol{\psi} = -\nabla_{\mathbf{U}} L$ inkl. exakter Rhie-Chow-Ableitung $\partial D_f/\partial\gamma_i$, End-to-End verifiziert per Complex-Step ($h_{\text{cs}} = 10^{-30}$) auf `< 10^{-9}`.
  * **Binomial-Revolve Checkpointing** ($\mathcal{O}(\sqrt{n_{\text{steps}}})$ Speicher) und überlauffreie **Kreisselmeier–Steinhauser (KS)**-Aggregation:
    $$q^{KS} = q_{\max} + \frac{1}{\gamma_{KS}} \ln \left[ \sum_{i=1}^{N_c} \exp\left(\gamma_{KS}(q_i - q_{\max})\right) \right]$$

### 3. Robuste Optimierung unter Unsicherheiten (Generalisierte FOSM statt Monte-Carlo-Zwang)
* Um Geometrie-, Randbedingungs- oder Materialunsicherheiten $\boldsymbol{\alpha} \sim (\boldsymbol{\mu}_{\alpha}, \boldsymbol{\Sigma}_{\alpha})$ direkt während der Topologieoptimierung zu berücksichtigen ($\Phi_g = \mu_g + \kappa \sigma_g$), implementiert `backend/optimization/` die **Generalisierte FOSM-Methode** ([`ArbitraryFunctionOptimization_s00158-023-03540-w.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/ArbitraryFunctionOptimization_s00158-023-03540-w.pdf)):
  $$\sigma_g^2 \approx \left(\frac{\partial g}{\partial \boldsymbol{\alpha}} - \boldsymbol{\lambda}_g^T \frac{\partial \mathbf{R}}{\partial \boldsymbol{\alpha}}\right)^T \boldsymbol{\Sigma}_{\alpha} \left(\frac{\partial g}{\partial \boldsymbol{\alpha}} - \boldsymbol{\lambda}_g^T \frac{\partial \mathbf{R}}{\partial \boldsymbol{\alpha}}\right)$$
* Damit kostet eine komplette robuste Topologieoptimierung **weniger als 3 zusätzliche Adjoint-Lösungen pro Iteration** (statt 1.000+ Monte-Carlo-Läufen), wobei Monte Carlo anschließend zur finalen Verifikation genutzt wird.

### 4. Zweistufige Globale + Lokale Suche mit In-Memory Warm-Start
* Für niedrig- bis mitteldimensionale Parameter- und Formoptimierungen (wie in [`optimization-curved-fir-tree-turbine-15.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/optimization-curved-fir-tree-turbine-15.pdf)) kombiniert die Engine:
  1. **Globale Exploration:** **PSO (Particle Swarm Optimization)** & **MIGA (Multi-Island Genetic Algorithm)** mit Sub-Populationen und periodischer Migration, parallelisiert über Rust `rayon`.
  2. **Schnelle lokale Verfeinerung:** **Downhill Simplex (Nelder-Mead)** (ableitungsfrei) bzw. **L-BFGS / MMA** (gradientenbasiert).
* **In-Memory Warm-Start:** Über `reset_and_update_parameters(params_ptr)` starten benachbarte Varianten direkt auf dem konvergierten Feld des Vorgängers (60–80 % weniger Iterationen).

---

## 5. Die implementierten Physik-Module (Phasen 3A–3G) & IPC-Brücke

Alle Kern-Multiphysikmodule sind als eigenständige C++20/OpenMP- (und optional CUDA-) Rechenkerne in `backend/solver/native/` mit laufzeitgeprüftem C-ABI (`abi/cfd_abi.toml`, 17 Structs) und JSON-RPC-IPC-Brücke (`backend/ipc/multiphysics_ipc.py`) umgesetzt:

1. **Flow, Energy, Rheology, Porous Media & Turbulence (Phase 2.5 & 3A):** SIMPLE/PISO, 4×4/5×5 Block-Coupled, Matrix-Free JFNK, All-Mach `ECKEP+HES` & Peng-Robinson-EOS, 23 Turbulenzmodelle ($k\text{-}\omega$ SST, SA-noft2, GEKO, QCR/EARSM/RSM, 3-/4-Gleichungs-Transition, WALE, IDDES), anisotropes Darcy-Forchheimer.
2. **Radiation & Multi-Region CHT (Phase 3B & 3B.2):** Konormale $3\times 3$-SPD-Tensor-CHT + $R_{\text{contact}}$ + Aitken-$\Delta^2$, P1-Marshak, GCL-pixeliertes $S_8$-`fvDOM` mit Sinkhorn-Knopp-Spiegelmatrix, Smith-(1982)-WSGGM und BVH-`S2S` (inkl. CUDA-Kernen).
3. **Acoustics (Phase 3C):** $2\times 2$-Block-`BSR2` Helmholtz-PML + $e^{-i\omega t}$-`CSL` (`ILU0`/`ISAI0`), Gor'kov-Strahlungskraft, Proudman-RANS-Rauschen & permeables/bewegtes Farassat-1A-FWH + Welch-PSD/Terzbänder.
4. **Species & Stiff Chemistry (Phase 3D):** GRI-3.0 `H2/O2/Ar` & `CH4/Air`, exakte analytische Troe/SRI/variable-$c_p$-Jacobi-Matrix, `ROS3P` & lineares M-Matrix-`MPRK22(alpha)`, `EDC`/`PaSR`-TCI, Wilke/Hirschfelder-Curtiss + Soret & Bosanquet/Thiele-Wandkatalyse.
5. **Multiphase VOF, Cavitation, DPM & Wall Film (Phase 3E):** 3D-Polyeder-`THINC/QQ`, iteratives Multi-Pass-`MULES`, 7-Term-Quartic-Krümmung + Balanced-Force-`CSF` (`p_rgh`), alle 4 $C^1$-Patankar-Kavitationsmodelle (`Schnerr-Sauer`/`Kunz`/`ZGB`/`Lee`), $O(1)$-`CellFaceCSR`-DPM + Ranz-Marshall + Bai-Gosman + 2D-Wandfilm.
6. **3D Solid-FVM, FSI/ALE/DGCL & Turbomachinery (Phase 3F):** Thermo-Elastizität + Total-Lagrangian SVK/Neo-Hookean PK1, Householder-Symmetrie, Newmark-$\beta$, Twice-MGS `IQN-ILS` + Dual-konservatives Wendland-$C^2$-RBF + Simpson-BDF2-DGCL, Fattal-Kupferman SPD Log-Conformation Euler'sche FSI & $4\times 4$-Rodrigues / $2\pi$-AMI / schiefsymmetrisches HB.
7. **Cluster C Specialty Physics (Phase 3G):** 2-RC-Thevenin-ECM + 4-Stufen Hatchard-Spotnitz Battery Thermal Runaway mit SEI-Tunnelbarriere, Ni et al. stromerhaltende 4-Schritt-MHD, poröse PICA-Pyrolyse/Ablation mit Transpirations-Blowing & Wendland-$C^2$ OPMIS SPH-FVM MLS.

---

## 6. Hardware-Abstraktion nach Präzisions-Klassen (Precision-Tier & Add-on Prinzip)

Der Solver wird **niemals hart auf einen bestimmten Chip-Hersteller programmiert**, sondern orientiert sich dynamisch an den **Fließkomma-Präzisionsklassen (`FP64`, `FP32`, `FP16`/`BF16`)**, die das jeweilige System zur Laufzeit bereitstellt:

### 1. Tier 1 — Verbindliche `FP64`-Basis (Immer vorhanden: Standard-CPU & optionale HPC-GPUs)
* **Jede moderne Standard-CPU (x86-64 Intel/AMD via AVX2/AVX-512 sowie ARM64) beherrscht natives Hardware-`FP64` (64-Bit IEEE-754 Double Precision) in voller Geschwindigkeit.**
* **Grundgesetz:** Der gesamte C++20/Rust-Solver läuft **immer zu 100 % eigenständig auf einer reinen Standard-CPU in `FP64`**, ohne dass eine spezielle GPU oder ein Cloud-Beschleuniger vorhanden sein muss.
* Alle Erhaltungsgleichungen (Masse, Impuls, Energie), Grenzschicht-Flüsse ($y^+ < 1$), steife Reaktionskinetik (`species_chem`) und äußeren Residuen ($\mathbf{r}_{\text{FP64}} = \mathbf{b} - \mathbf{A}\mathbf{p}$) werden zwingend in `FP64` ausgewertet.
* Wenn ein vollwertiger `FP64`-HPC-Beschleuniger im System steckt (z. B. **AMD Instinct MI300X / MI430X** mit HBM-Speicher), kann Tier 1 nahtlos darauf ausgelagert werden.

### 2. Tier 2 — Optionales `FP16` / `BF16` / `FP32` Booster-Add-on (Consumer-GPUs, NPUs, TPUs & KI-ASICs)
Viele Systeme (normale Gaming-/Workstation-GPUs wie GeForce RTX / Radeon, integrierte NPUs oder Cloud-Transformer-ASICs wie Google TPU) besitzen extrem schnelle `FP16`/`BF16`/`FP32`-Einheiten, aber kein (oder nur stark gedrosseltes) `FP64`.
* **Modulares Add-on-Prinzip (`PrecisionAddon::LowPrecisionBooster`):**  
  Wenn das System solche `FP16`/`BF16`/`FP32`-Einheiten bereitstellt, werden sie **optional als reiner Vorberechnungs- & Beschleunigungs-Booster** zugeschaltet – ohne die `FP64`-Physik zu verfälschen:
  1. **Turbo-Initialisierung via `FP16`/`BF16`-Interpolationsfeld (`FieldInitializerAddon`):**  
     Vor dem eigentlichen `FP64`-Lauf erzeugt das `FP16`/`BF16`-Add-on (per schneller Grob-Iteration, Mehrgitter-Interpolation oder GNN/FNO-Surrogat) in wenigen Millisekunden ein hochgenaues Startfeld $(\mathbf{u}_{\text{init}}, p_{\text{init}}, T_{\text{init}})$ und konvertiert es per **Upcast (`FP16` $\rightarrow$ `FP64`)** in den Hauptspeicher. Der `FP64`-Hauptsolver spart dadurch 70–90 % der Einlauf-Iterationen, behält aber 100 % `FP64`-Endgenauigkeit.
  2. **Mixed-Precision Iterative Refinement (`InnerPreconditionerAddon`):**  
     Beim Lösen der Druck-Poisson-Matrix wird das äußere Residuum $\mathbf{r}_{\text{FP64}} = \mathbf{b} - \mathbf{A}\mathbf{p}^{(k)}$ strikt in `FP64` auf der CPU/HPC-Einheit berechnet, auf `FP16`/`FP32` heruntergecastet (`Downcast`), die grobe Korrektur $\mathbf{A}_{\text{low}} \Delta \mathbf{p}_{\text{low}} \approx \mathbf{r}_{\text{low}}$ auf dem schnellen Add-on gelöst und als `FP64`-Update $\mathbf{p}^{(k+1)} = \mathbf{p}^{(k)} + \text{Upcast}(\Delta \mathbf{p}_{\text{low}})$ zurückgegeben.
### 3. System-Check, Auto-Tuner (`hardware_profile.json`) & Vendor-Dispatch
Beim ersten Start (oder auf Knopfdruck im Cockpit) führt das System-Modul `backend/core/hardware_discovery` einen **automatischen Hardware-Check & 5-Sekunden-Mikrobenchmark** durch:
* **Erkennung der System-Topologie:**
  * Befehlssatz (x86-64 AVX2/AVX-512, ARM64 NEON/SVE, RISC-V RVV), L1/L2/L3-Cachegrößen pro Kern, Hybrid-Topologie (Intel P-Cores vs. E-Cores, AMD CCDs, NUMA-Knoten) sowie optionale GPUs/NPUs/ASICs.
* **Auto-Tuning & Hersteller-Weiche (Vendor Dispatch):**
  * Bestimmt die optimale Cache-Blockgröße (`TILE_SIZE`) für das *Cuthill-McKee / Morton Space-Filling Curve* Gitter-Layout und speichert sie in `hardware_profile.json`.
  * Lädt dynamisch das schnellste verfügbare Mathe-Backend des erkannten Herstellers (z. B. **Intel oneAPI MKL** auf Intel-CPUs, **AMD AOCL / ROCm** auf AMD, **NVIDIA CUDA / cuSPARSE** auf GeForce/HPC-GPUs, **Apple Accelerate / ARMPL** auf ARM64) mit automatischem Fallback auf unseren eigenen C++20/OpenMP-Standardkern.

### 4. Automatisches Redistributing & Dynamic Load Balancing (`DynamicRedistributor`)
In Multiphysics- und Optimierungsläufen verschiebt sich die Rechenlast ständig (z. B. wandernde Flammen-/Zündfronten in `species_chem`, wachsende SPH-Blasen in `multiphase`, SIMP-Zellen die von Fluid $\gamma_i=1$ zu Festkörper $\gamma_i=0$ werden, oder wenn Windows im Hintergrund einen P-Core belastet).  
Da unser Solver alle Felder als flache Arrays **im gemeinsamen RAM** hält, entfällt das langsame Dateisystem-Neuschreiben klassischer Solver (`redistributePar`):

1. **Echtzeit-Telemetrie pro Partition:**
   * Jede Partition $p$ misst in jedem Zeitschritt ihre tatsächliche Rechenzeit $t_p$ sowie die zellweise Kostenverteilung $w_i$ (z. B. Anzahl benötigter Chemie-Substeps oder SPH-Nachbarn).
   * Überschreitet der **Imbalance-Faktor** den Schwellenwert
     $$I = \frac{\max_p(t_p)}{\overline{t}_p} > 1{,}08 \quad (> 8\,\% \text{ Last-Ungleichgewicht}),$$
     wird automatisch das **Dynamic Redistributing** ausgelöst.
2. **Stufe A — Sofortiges Lock-Free Work-Stealing (innerhalb desselben Zeitschritts, $< 5\,\mu\text{s}$):**
   * Für zelllokale Schwerstarbeit (steife Reaktionskinetik-ODEs, EOS, Strahlungs-Richtungen, DPM/SPH-Partikel) greifen fertig gewordene Kerne über eine *Work-Stealing-Queue* (`rayon` / C++ Task-Pool) sofort auf die verbleibenden Gitter-Tiles überlasteter Partitionen zu.
3. **Stufe B — Zero-Copy Partitionsgrenzen-Verschiebung (Space-Filling Curve Shifting, $0\text{ ms}$ Kopier-Overhead):**
   * Da die Gitterzellen entlang einer raumfüllenden Kurve (**Morton / Hilbert / Reverse Cuthill-McKee**) im RAM sortiert sind, werden bei einem Ungleichgewicht einfach die Partitions-Start-/End-Zeiger (`partition_range[p] = [start_i, end_i)`) anhand der gemessenen Zellgewichte $w_i$ neu berechnet:
     $$\sum_{i = \text{start}_p}^{\text{end}_p - 1} w_i \approx \frac{\text{CoreSpeed}_p}{\sum_k \text{CoreSpeed}_k} \sum_{i=1}^{N_c} w_i$$
   * **Der Clou:** Es muss **kein einziges Datenbyte im RAM umkopiert werden** – die überlastete Partition gibt einfach ihre Rand-Blöcke (Tiles) per Zeiger-Verschiebung an den schnelleren Nachbarkern ab!

---

## 7. Quantum-Ready Horizon: Optionale Schnittstellen für QPU-Ko-Prozessoren

Aufbauend auf der mikroskopischen Quanten-Gas-Kinetik und der **Madelung-Isomorphie** ($\psi(\mathbf{x},t) = \sqrt{\rho}\,e^{iS/\hbar}$) definiert die Architektur drei standardisierte Plug-in-Schnittstellen (`backend/optimization/quantum_bridge/`), um zukünftige Quanten-Ko-Prozessoren (QPUs) als optionale Add-ons einzubinden:

1. **`LinearSolverBackend::QuantumVQLS_HHL` (Fehlertolerante Gate-QPUs, z. B. *Google Willow & Nachfolger*):**
   * Exportiert den symmetrisch positiv-definiten Graph-Laplacian der Druck-Poisson-Gleichung ($\mathbf{A}\mathbf{p} = \mathbf{b}$) als dünnbesetztes Block-Encoding für Variational Quantum Linear Solvers (VQLS) bzw. HHL-Algorithmen ($\mathcal{O}(\text{polylog}(N_c))$ Skalierung).
2. **`TopologyOptimizer::QuantumQUBO_QAOA` (Hybride Supraleiter-/Annealing-QPUs, z. B. *IBM Nighthawk / Heron*):**
   * Formuliert diskrete $0/1$-Materialverteilungs- und Kanalnetzwerk-Probleme als quadratisches binäres Optimierungsproblem ($\min_{\boldsymbol{\gamma} \in \{0,1\}^N} \boldsymbol{\gamma}^T \mathbf{Q} \boldsymbol{\gamma}$) für QAOA und Quantum Annealing, sowie VQE-Schnittstellen für Ab-initio-Reaktionsbarrieren ($E_a$).
3. **`QuantumFluidKernel::Madelung_QLBM` (Skalierbare topologische QPUs, z. B. *Microsoft Majorana 1*):**
   * Experimenteller Rechenkern für die **Hydrodynamic Schrödinger Equation (Madelung-Fluss)** und **Quantum Lattice Boltzmann (QLBM)** / Carleman-Linearisierung zur unitären Quantensimulation von Wirbel- und Mehrphasenströmungen.
