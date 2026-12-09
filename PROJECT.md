# Project: CFDSolver / MultiphysicsSolver Platform — Current Status & Architecture Summary

> **Status (2026-12-09):** **Phasen 1, 2.0 (Sprints 1–3), 2.5 (Dual-Mode C++20/CUDA Solver) und 3A–3G (alle Multiphysik-Module + IPC-Brücke)** sind abgeschlossen und verifiziert (**100/100** CPU+GPU-Solver- & IPC-Tests grün, **17** C-ABI-Structs bytegenau geprüft). Nächster Hauptmeilenstein: **Phase 4 — Differenzierbare Physik, Diskreter IFT-Adjoint, GCMMA-TopOpt, STEP-NURBS & FOSM (`backend/optimization/`)** sowie das native **Rust `wgpu + egui` Cockpit (`frontend/`)**.

---

## 1. Active Platform Stack (Normative Reality)
- **Mesher Core (`backend/meshing/` & `backend/meshing/native/`):** Google-Style C++20/OpenMP 16-Byte Morton-Octree (218 B/Zelle bei 6,12 Mio. Zellen), Strategie-C konforme 3D-Grenzschicht + quadratische Prismen-Jacobi-Schranke, `FeatureGraph` + Weingarten-Krümmung, BVH-`ZoneDetect`, QEF-Feature-Snap, `MeshErrorMap` & `P0–P4`-Orakel, verifiziert gegen WSL2 OpenFOAM v2606 `checkMesh`/`simpleFoam`.
- **Solver Core (`backend/solver/` & `backend/solver/native/`):** Google-Style C++20/OpenMP + CUDA 12.9 (`sm_61+`) 4-Quadranten-FVM-Backbone:
  - **Core Flow (2.5A–D):** SIMPLE/PISO, 4×4/5×5 Block-Coupled (MRF, Coriolis, CHT), Matrix-Free JFNK, All-Mach `ECKEP+HES` & Peng-Robinson-EOS, Harmonic Balance, GPU-FGMRES (`Q6_NEWTON`, `ISAI(0)`, `X-MCGS`) + Mixed-Precision `GMRES-IR`.
  - **Phase 3A–3G Multiphysik:** 23 Turbulenzmodelle (`3A`), CPU/CUDA-Strahlung (`P1`/`fvDOM`/`WSGGM`/`BVH-S2S`) + anisotropes $3\times 3$-CHT (`3B`), Akustik (`Helmholtz-PML`/`CSL`/`Gor'kov`/`Proudman`/`Farassat-1A FWH`, `3C`), Spezies & steife Chemie (`ROS3P`/`MPRK22`/`EDC`/`PaSR`/Wilke/Soret/Katalyse, `3D`), Mehrphasen VOF/CSF/4-Modell-Kavitation/$O(1)$-DPM/2D-EWF (`3E`), 3D Solid-FVM/FSI (`IQN-ILS`/RBF-ALE/Simpson-BDF2-DGCL/Eulerian Log-Conformation/AMI/HB, `3F`) & Cluster C (Battery 2-RC/Hatchard–Spotnitz, 4-Step MHD, PICA TPS Ablation, OPMIS SPH–FVM, `3G`).
- **Rust Fast I/O & Live Streaming (`backend/native_rust/foam_fast_io/`):** Zero-Copy `mmap` (`MPHYS002`), OpenFOAM-Binär-I/O (`catch_unwind`) & absturzsicherer OS-SHM-v3-SPMC-Ring (`CFDFLD03`) mit Reader-Leases.
- **IPC & Orchestrierung (`backend/ipc/`, `backend/solver/multiphysics_pipeline.py`):** JSON-RPC-2.0/NDJSON-Service (`physics.capabilities`, `solver.run_multiphysics`, `solver.start`), Port-Hamiltonian-Dirac-SI/Passivitäts-Auditor und Multi-Step-Warm-Start-Orchestrierung.

---

## 2. Completed Milestones Archive
| Phase / Milestone | Scope | Status |
| :--- | :--- | :--- |
| **Phase 1** | CAD Ingestion (STEP/STL/OBJ/NX), Surface Audit, OpenFOAM Reference & Literature Survey | **DONE** |
| **Phase 2.0 (Sprints 1–3, M1–M5)** | Mesher Audit Remediation (R1–R13, `AUD-001..044`), Pass-Pipeline, Morton-Octree, Strategy-C BL, `FeatureGraph`, WSL2 OpenFOAM v2606 Gate | **DONE** |
| **Phase 2.5 (Sprints 2.5A–D)** | Native C++20/CUDA Coupled/PISO/JFNK Solver, GPU-FGMRES, In-Situ Postproc, Rust OS-SHM v3 | **DONE** |
| **Phase 3 (3A–3G + IPC)** | All 7 Backend Multiphysics Modules, `MultiphysicsOrchestrator`, Port-Hamiltonian Auditor & IPC Bridge | **DONE** |
| **Phase 4 (Next)** | `backend/optimization/`: Discrete IFT-Adjoint (incl. Rhie-Chow $\partial D_f/\partial\gamma_i$), GCMMA TopOpt, STEP-NURBS Shape Opt, PSO/MIGA, Generalized FOSM & ASME V&V 20 | **READY TO START** |
| **Phase 3 UI / Phase 5** | Native Rust `wgpu + egui` Cockpit (`frontend/`) & Distributed MPI-SFC / Quantum-Ready Bridge | **PLANNED** |

---

## 3. Normative References & Non-Negotiable Rules
See [`AGENTS.md`](AGENTS.md), [`INVARIANTS.md`](INVARIANTS.md), [`CONTRACTS.md`](CONTRACTS.md), [`ARCHITECTURE.md`](ARCHITECTURE.md), [`ROADMAP.md`](ROADMAP.md), and [`SUGGESTIONS_BACKEND.md`](SUGGESTIONS_BACKEND.md) (§18 for the binding Phase-4 optimization contract).
