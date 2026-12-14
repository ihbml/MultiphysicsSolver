# Project: CFDSolver / MultiphysicsSolver Platform — Current Status & Architecture Summary

> **Status (2026-12-14):** **Phasen 1, 2.0 (Sprints 1–3), 2.5 (Dual-Mode C++20/CUDA Solver), 3A–3G (alle Multiphysik-Module + IPC-Brücke), Phase 4 (Stufen 1–4 + Dual-Transport-IPC-Server), Phase 5A (FreeMHD-DtN, All-Mach IMEX-MHD, Koopman-TDFN Batterie + ROS2 Runaway, PEMWE/PEMFC & 4 CUDA-Kerne), Phase 5C (LPBF/Fresnel-Raytracing, High-Wi Bernoulli-Fréchet Log-Conformation, 4-Wege-GPU-CFD-DEM, QMOM/EQMOM & 4 CUDA-Kerne) und Phase 5D (4-Regime Messinger/Myers-Icing `faMesh`, All-Knudsen `AP-DUGKS` + Charring-Ablation, LTNE/3D-Biot Poroelastizität, monolithische Vibroakustik & 4 CUDA-Kerne)** sind abgeschlossen und verifiziert. Nächster Hauptmeilenstein: **Cloud-HPC-Clustering (Compute Engine) + Rust IPC/Cluster Gateway & Remote Worker Daemon** sowie das native **Rust `wgpu + egui` Cockpit (`frontend/`)**.

---

## 1. Active Platform Stack (Normative Reality)
- **Mesher Core (`backend/meshing/` & `backend/meshing/native/`):** Google-Style C++20/OpenMP 16-Byte Morton-Octree (218 B/Zelle bei 6,12 Mio. Zellen), Strategie-C konforme 3D-Grenzschicht + quadratische Prismen-Jacobi-Schranke, `FeatureGraph` + Weingarten-Krümmung, BVH-`ZoneDetect`, QEF-Feature-Snap, `MeshErrorMap` & `P0–P4`-Orakel, verifiziert gegen WSL2 OpenFOAM v2606 `checkMesh`/`simpleFoam`.
- **Solver Core (`backend/solver/` & `backend/solver/native/`):** Google-Style C++20/OpenMP + CUDA 12.9 (`sm_61+`) 4-Quadranten-FVM-Backbone:
  - **Core Flow (2.5A–D):** SIMPLE/PISO, 4×4/5×5 Block-Coupled (MRF, Coriolis, CHT), Matrix-Free JFNK, All-Mach `ECKEP+HES` & Peng-Robinson-EOS, Harmonic Balance, GPU-FGMRES (`Q6_NEWTON`, `ISAI(0)`, `X-MCGS`) + Mixed-Precision `GMRES-IR`.
  - **Phase 3A–3G Multiphysik:** 23 Turbulenzmodelle (`3A`), CPU/CUDA-Strahlung (`P1`/`fvDOM`/`WSGGM`/`BVH-S2S`) + anisotropes $3\times 3$-CHT (`3B`), Akustik (`Helmholtz-PML`/`CSL`/`Gor'kov`/`Proudman`/`Farassat-1A FWH`, `3C`), Spezies & steife Chemie (`ROS3P`/`MPRK22`/`EDC`/`PaSR`/Wilke/Soret/Katalyse, `3D`), Mehrphasen VOF/CSF/4-Modell-Kavitation/$O(1)$-DPM/2D-EWF (`3E`), 3D Solid-FVM/FSI (`IQN-ILS`/RBF-ALE/Simpson-BDF2-DGCL/Eulerian Log-Conformation/AMI/HB, `3F`) & Cluster C (Battery 2-RC/Hatchard–Spotnitz, 4-Step MHD, PICA TPS Ablation, OPMIS SPH–FVM, `3G`).
- **Rust Fast I/O & Live Streaming (`backend/native_rust/foam_fast_io/`):** Zero-Copy `mmap` (`MPHYS002`), OpenFOAM-Binär-I/O (`catch_unwind`) & absturzsicherer OS-SHM-v3-SPMC-Ring (`CFDFLD03`) mit Reader-Leases.
- **Optimization Core (`backend/optimization/` & `backend/solver/native/include/opt_*.hpp`):** Einheitlicher `OptEvalResult`-Vertrag über alle 4 Stufen: **Stufe 1** (C++20 Brinkman-CHT + Two-Stage-CPR + FVM-Helmholtz + GCMMA + Multi-Stufen-Homotopie `Da=1e-7`), **Stufe 2** (C++20 `OptSpAD` Polyeder-Geometrie-Adjoint `< 5e-13` + NURBS/Farin-$G^1$/RBF/FFD/CAD-DAG + SLSQP), **Stufe 3** (DE/PSO/LHS + diversifizierter Top-K Hand-off an SLSQP), **Stufe 4** (3-Feld-Robust Eroded/Intermediate/Dilated, Generalisiertes FOSM $\le 3$ Adjoints/Iter, Stromberg 23-Class Super-Elements Body-Fitted Bridge → Stufe-2-Finish).
- **IPC & Orchestrierung (`backend/ipc/`, `backend/solver/multiphysics_pipeline.py`):** Dual-Transport-Async-Server (`CfdIpcServer` für TCP-NDJSON, RFC-6455-WebSocket, HTTP `/health` & `/capabilities`, Bearer-Auth & `stdio` via `python -m backend.ipc`), Python-Client-SDK (`CfdIpcClient`), nicht-blockierende Async-Optimierungsjobs (`optimization.start`, `jobs.status`, `jobs.list`, `jobs.cancel`, `telemetry.history`, Live-`telemetry.event`-Push), JSON-RPC-2.0-Service (`physics.capabilities`, `solver.run_multiphysics`, `optimization.capabilities`, `optimization.run`, `.npz`+JSON-Checkpointing), Port-Hamiltonian-Dirac-SI/Passivitäts-Auditor und Multi-Step-Warm-Start-Orchestrierung.

---

## 2. Completed Milestones Archive
| Phase / Milestone | Scope | Status |
| :--- | :--- | :--- |
| **Phase 1** | CAD Ingestion (STEP/STL/OBJ/NX), Surface Audit, OpenFOAM Reference & Literature Survey | **DONE** |
| **Phase 2.0 (Sprints 1–3, M1–M5)** | Mesher Audit Remediation (R1–R13, `AUD-001..044`), Pass-Pipeline, Morton-Octree, Strategy-C BL, `FeatureGraph`, WSL2 OpenFOAM v2606 Gate | **DONE** |
| **Phase 2.5 (Sprints 2.5A–D)** | Native C++20/CUDA Coupled/PISO/JFNK Solver, GPU-FGMRES, In-Situ Postproc, Rust OS-SHM v3 | **DONE** |
| **Phase 3 (3A–3G + IPC)** | All 7 Backend Multiphysics Modules, `MultiphysicsOrchestrator`, Port-Hamiltonian Auditor & IPC Bridge | **DONE** |
| **Phase 4 (Stages 1–4 + IPC)** | `backend/optimization/` & `backend/ipc/optimization_ipc.py`: Discrete IFT-Adjoint (`Da=1e-7`, Rhie-Chow $\partial D_f/\partial\gamma_i$), GCMMA TopOpt, `OptSpAD` Shape-Adjoint + NURBS/FFD/CAD SLSQP, DE/PSO/LHS + Local Hand-Off, 3-Field Robust, Generalized FOSM ($\le 3$ Adjoints) & Super-Elements Body-Fitted Bridge | **DONE** |
| **Phase 5A (EM, IMEX-MHD & Electrochem)** | FreeMHD Spherical Harmonic DtN (Woodbury-Cholesky), Low-$R_m$ `A-phi` + 2-Pass Hodge, All-Mach/All-Alfvén IMEX-MHD (4 Realgas-EOS + Supersonic-Adv), Koopman-TDFN (`M<=12`) + 400-CV SDIRK2 + ROS2 Runaway Handoff, PEMWE/PEMFC + Leverett-J & 4 Gather-Only CUDA-Kerne | **DONE** |
| **Phase 5C (LPBF, High-Wi & DEM/QMOM)** | Kahan-kompensiertes LPBF-Stefan/Birikh + Multi-Bounce-Fresnel-Raytracing, Bernoulli-Fréchet Log-Conformation (`Wi=25`, 0 Entropie-Exzess), 32-Band-MDR-Mindlin 4-Wege-CFD-DEM (Morton-Hash, Sphäroide/Platelets), Wheeler QMOM/EQMOM & 4 Gather-Only CUDA-Kerne | **DONE** |
| **Phase 5D (Icing, DUGKS/Ablation, Biot & Vibro)** | 4-Regime Messinger/Myers-Icing (`faMesh` + Gather-Only Runback CSR), All-Knudsen `AP-DUGKS` (Knudsen-Minimum, 4×4-Gram-Shakhov, Hybrid-`Kn_GLL`), Charring-Pyrolyse/Ablation + Mickley-Blowing, LTNE/HEX, Monolithische Terzaghi-Biot (+ Undrained-Stab), Komplexe Solid-FVM↔Helmholtz-PML Vibroakustik (Added-Mass-Shift) & 4 Gather-Only CUDA-Kerne | **DONE** |
| **Phase 3 UI / Phase 5** | Native Rust `wgpu + egui` Cockpit (`frontend/`), Rust IPC/Cluster Gateway & Remote Worker Daemon (`tokio`/mTLS) & Distributed MPI-SFC / Quantum-Ready Bridge | **PLANNED** |

---

## 3. Normative References & Non-Negotiable Rules
See [`AGENTS.md`](AGENTS.md), [`INVARIANTS.md`](INVARIANTS.md), [`CONTRACTS.md`](CONTRACTS.md), [`ARCHITECTURE.md`](ARCHITECTURE.md), [`ROADMAP.md`](ROADMAP.md), and [`SUGGESTIONS_BACKEND.md`](SUGGESTIONS_BACKEND.md) (§18 for the binding Phase-4 optimization contract).
