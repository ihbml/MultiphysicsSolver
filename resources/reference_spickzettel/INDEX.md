# Master-Bookmarks & Spickzettel-Index (`reference_spickzettel`)
> **Zweck:** Zentrales Lesezeichen-Verzeichnis (Bookmarks) für dich und alle KI-Instanzen (*Antigravity / Gemini, Carbon, Claude Opus 5.5*).  
> **Grundgesetz:** Wir bauen **keinen** abhängigen Bibliotheks-Flickenteppich, sondern schreiben **100 % eigenständigen C++ / Modern Fortran / Rust Code** und nutzen diese **23 geklonten Referenz-Repos + `OpenFOAM_base` + 7 Fachpaper** als direkten Spickzettel für die besten Algorithmen.

---

## Schnell-Navigation (Kategorien)
1. [Kategorie 1: CAD, B-Rep, Implizite Geometrie & Wasserdichte Boolesche Schnitte (`CAD/`)](#1-kategorie-cad--b-rep-implizite-geometrie--boolesche-schnitte)
2. [Kategorie 2: 3D-Meshing, Cut-Cell, Octree & Level-Set-Vernetzungen (`Meshing/`)](#2-kategorie-meshing--3d-vernetzung-cut-cell-octree--level-set)
3. [Kategorie 3: CFD, Graph-FVM, Adjoint & SPH-FVM Kopplung (`CFD_Multiphysics/` & `OpenFOAM_base`)](#3-kategorie-cfd_multiphysics--graph-fvm-adjoint--sph-fvm-kopplung)
4. [Kategorie 4: Gleichungslöser, Algebraic Multigrid (AMG) & Mixed-Precision HPC (`LinearSolvers_HPC/`)](#4-kategorie-linearsolvers_hpc--amg-drucklöser--mixed-precision-fp16fp64)
5. [Kategorie 5: Topologieoptimierung (SIMP, MMA, FOSM), Schwarm (PSO/MIGA) & Auto-Diff (`Optimization_AD/`)](#5-kategorie-optimization_ad--simp-mma-fosm-psomiga--auto-diff)
6. [Kategorie 6: Reaktionskinetik, Realgas-Thermodynamik & Steife ODE-Löser (`Thermo_Chemistry_Physics/`)](#6-kategorie-thermo_chemistry_physics--kinetik-realgas--steife-odes)
7. [Kategorie 7: Wissenschaftliche Paper-Bookmarks (`resources/papers/`)](#7-kategorie-papers--die-schlüsselpublikationen--dissertationen-im-direktzugriff)
8. [Kategorie 7b: Die besten LMArena Mesher- & Solver-Spickzettel (`LMArena/Mesher/` & `LMArena/Solver/`)](#7b-kategorie-lmarena--die-besten-mesher---solver-spickzettel-lmarenamesher--lmarenasolver)
9. [Kategorie 7c: Die besten LMArena Frontend-, Post-Processing- & CAD-Format-Spickzettel (`LMArena/Frontend/` & `LMArena/CAD/`)](#7c-kategorie-lmarenafrontend--cad--native-wgpuegui-cockpits-wgsl-shader-cfdfld03-in-situ-post-processing--axcad)
10. [Kategorie 7d–7l: Vierte bis Zwölfte LMArena-Charge (Boundary-Layer, All-Mach, Phase-3B..3F, Phase-4 Adjoint/NURBS/SIMP-MMA/FOSM & Phase-5A/5C/5D MHD/Electrochem, LPBF/Visco/DEM-QMOM, Icing/V-DUGKS/Biot/Vibro)](#7d-vierte-lmarena-charge-grenzschicht-mesher-3d-mmsadjoint-verifikation-all-machsph-fvm-cluster-c--cluster-a-neu-vom-2122112026)
11. [Gold-Snippets & Direkt-Lesezeichen (Snippets 1–48)](#8-gold-snippets--direkt-lesezeichen-wichtigste-codeblöcke-mit-zeilennummern)

---

## 1. Kategorie `CAD` — B-Rep, Implizite Geometrie & Boolesche Schnitte
Ordner: [`resources/reference_spickzettel/CAD/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/CAD)

| Repository | Wichtigste Bookmark-Dateien (Direkt-Links) | Wofür wir diesen Spickzettel nutzen |
| :--- | :--- | :--- |
| **[`truck`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/CAD/truck)** *(Reines Rust CAD)* | • [`truck-stepio/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/CAD/truck/truck-stepio) *(STEP-Parser & Exporter in Rust)*<br/>• [`truck-shapeops/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/CAD/truck/truck-shapeops) *(NURBS Boolesche Schnitte)*<br/>• [`truck-meshalgo/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/CAD/truck/truck-meshalgo) *(Oberflächen-Triangulierung)*<br/>• [`truck-topology/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/CAD/truck/truck-topology) *(Vertices, Edges, Faces, Shells)* | Moderne, speichersichere Rust-Vorlage für unseren STEP-Reader und B-Rep-Topologiekern (100x kompakter als OpenCASCADE). |
| **[`manifold`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/CAD/manifold)** *(Garantiert wasserdichtes C++)* | • [`boolean3.cpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/CAD/manifold/src/boolean3.cpp) *(3D Boolesche Verschneidung)*<br/>• [`csg_tree.cpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/CAD/manifold/src/csg_tree.cpp) *(CSG Baum-Auswertung)*<br/>• [`sdf.cpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/CAD/manifold/src/sdf.cpp) *(Level-Set / Marching Tetrahedra)*<br/>• [`smoothing.cpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/CAD/manifold/src/smoothing.cpp) *(Netz-Glättung)* | Garantiert **2-Manifold (100 % wasserdichte)** Boolesche Operationen, um aus einem CAD-Bauteil das negative Fluid-Strömungsvolumen ohne Mikrolöcher auszuschneiden. |
| **[`libigl`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/CAD/libigl)** *(ETH Zürich / NYU Header-Only C++)* | • [`signed_distance.cpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/CAD/libigl/include/igl/signed_distance.cpp) *(Exakter Wandabstand SDF)*<br/>• [`fast_winding_number.cpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/CAD/libigl/include/igl/fast_winding_number.cpp) *(Innen/Außen-Test für $\gamma_i$)*<br/>• [`marching_cubes.cpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/CAD/libigl/include/igl/marching_cubes.cpp) *(SIMP $\gamma_i \to$ glattes CAD-Netz)* | **Fast Winding Numbers** entscheiden für Millionen CFD-Zellen in Millisekunden, ob eine Zelle im Festkörper ($\gamma_i=0$) oder Fluid ($\gamma_i=1$) liegt; `marching_cubes` gewinnt aus dem optimierten SIMP-Feld das fertige Bauteil zurück. |
| **[`openvdb`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/CAD/openvdb)** *(OpenVDB & NanoVDB)* | • [`nanovdb/NanoVDB.h`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/CAD/openvdb/nanovdb/nanovdb/NanoVDB.h) *(Single-Header Octree/Level-Set)*<br/>• [`openvdb/tools/LevelSetAdvect.h`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/CAD/openvdb/openvdb/openvdb/tools/LevelSetAdvect.h) | Datenstruktur-Blaupause für flache, GPU-/SIMD-freundliche hierarchische Octree-Gitter und Level-Set-Transport ($\psi$). |
| **[`solvespace`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/CAD/solvespace)** *(Parametrischer 3D-Kernel)* | • [`src/constrainteq.cpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/CAD/solvespace/src/constrainteq.cpp) *(Geometrischer Gleichungslöser)*<br/>• [`src/srf/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/CAD/solvespace/src/srf) *(Kompakter NURBS-Flächenkern)* | Zeigt, wie ein kompletter parametrischer CAD-Constraint-Solver (Abstände, Radien, Winkel für Formoptimierung) in wenigen tausend Zeilen C++ funktioniert. |
| **[`OCCT`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/CAD/OCCT)** *(OpenCASCADE)* | • [`src/STEPControl/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/CAD/OCCT/src/STEPControl) *(Vollständiger ISO-STEP-Standard)*<br/>• [`src/BRepMesh/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/CAD/OCCT/src/BRepMesh) *(B-Rep Tessellierung)* | Nachschlagewerk für seltene ISO-10303-STEP-Spezialfälle (AP203/214/242). |

---

## 2. Kategorie `Meshing` — 3D-Vernetzung, Cut-Cell, Octree & Level-Set
Ordner: [`resources/reference_spickzettel/Meshing/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/Meshing)

| Repository | Wichtigste Bookmark-Dateien (Direkt-Links) | Wofür wir diesen Spickzettel nutzen |
| :--- | :--- | :--- |
| **[`fTetWild`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/Meshing/fTetWild)** *(Kugelsicherer 3D-Mesher)* | • [`CutMesh.cpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/Meshing/fTetWild/src/CutMesh.cpp) *(Zellen entlang CAD-Dreiecken schneiden)*<br/>• [`FloatTetDelaunay.cpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/Meshing/fTetWild/src/FloatTetDelaunay.cpp)<br/>• [`MeshImprovement.cpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/Meshing/fTetWild/src/MeshImprovement.cpp) *(Qualitäts-Optimierung)* | `CutMesh.cpp` und `MeshImprovement.cpp` sind die perfekte Vorlage für unseren eigenen Cut-Cell-/Tetraeder-Vernetzungsalgorithmus, der selbst bei kaputten STL-Dateien nie abstürzt. |
| **[`mmg`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/Meshing/mmg)** *(Level-Set & Anisotropes Remeshing)* | • [`src/mmg3d/mmg3d1.c`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/Meshing/mmg/src/mmg3d/mmg3d1.c)<br/>• [`src/mmg3d/mmg3d2.c`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/Meshing/mmg/src/mmg3d/mmg3d2.c) *(Implizites Level-Set $\psi = 0$ Meshing!)* | `mmg3d2.c` zeigt, wie man eine **Level-Set-Nullkontur ($\psi = 0$)** aus unserer Topologieoptimierung direkt als messerscharfe Kante in ein bestehendes 3D-Gitter schneidet! |
| **[`gmsh`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/Meshing/gmsh)** *(3D-FVM & Grenzschichten)* | • [`src/mesh/meshGRegion.cpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/Meshing/gmsh/src/mesh/meshGRegion.cpp) *(3D-Volumenvernetzung)*<br/>• [`src/mesh/meshGRegionBoundaryLayer.cpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/Meshing/gmsh/src/mesh/meshGRegionBoundaryLayer.cpp) | Referenz für das Aufwachsen von **Grenzschicht-Prismen (Boundary Layer Extrusion für $y^+ < 1$)** an gekrümmten Wänden. |
| **[`tetgen`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/Meshing/tetgen)** *(Kompakter Delaunay-Kern)* | • [`tetgen.cxx`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/Meshing/tetgen/tetgen.cxx) & [`predicates.cxx`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/Meshing/tetgen/predicates.cxx) | Exakte geometrische Prädikate (`orient3d`, `insphere` von Shewchuk) gegen Rundungsfehler bei spitzen Winkeln. |

---

## 3. Kategorie `CFD_Multiphysics` — Graph-FVM, Adjoint & SPH-FVM Kopplung
Ordner: [`resources/reference_spickzettel/CFD_Multiphysics/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/CFD_Multiphysics) & [`OpenFOAM_base/`](file:///G:/Datein/Projects/CFDSolver/OpenFOAM_base/openfoam/src)

| Repository | Wichtigste Bookmark-Dateien (Direkt-Links) | Wofür wir diesen Spickzettel nutzen |
| :--- | :--- | :--- |
| **[`SU2`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/CFD_Multiphysics/SU2)** *(Stanford Unstructured FVM + Adjoint)* | • [`SU2_CFD/src/numerics/flow/convection/hllc.cpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/CFD_Multiphysics/SU2/SU2_CFD/src/numerics/flow/convection/hllc.cpp)<br/>• [`SU2_CFD/src/numerics/flow/convection/roe.cpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/CFD_Multiphysics/SU2/SU2_CFD/src/numerics/flow/convection/roe.cpp)<br/>• [`SU2_CFD/src/solvers/CFVMFlowSolverBase.inl`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/CFD_Multiphysics/SU2/SU2_CFD/include/solvers/CFVMFlowSolverBase.inl)<br/>• [`SU2_CFD/src/drivers/CDiscAdjSinglezoneDriver.cpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/CFD_Multiphysics/SU2/SU2_CFD/src/drivers/CDiscAdjSinglezoneDriver.cpp) | Sauberer, makroloser C++-Spickzettel für unstrukturierte FVM-Flüsse (HLLC, Roe, AUSM), Grenzschicht-Turbulenz ($k-\omega$ SST, SA) und diskrete Adjoint-Schleifen. |
| **[`SPHinXsys`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/CFD_Multiphysics/SPHinXsys)** *(TU München Eulerian SPH + FVM)* | • [`eulerian_riemann_solver.cpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/CFD_Multiphysics/SPHinXsys/src/shared/particle_dynamics/fluid_dynamics/eulerian_fluid_dynamics/eulerian_riemann_solver.cpp) *(HLLC mit Limiter $\beta_{HLLC}$)*<br/>• [`eulerian_ghost_boundary.cpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/CFD_Multiphysics/SPHinXsys/src/shared/particle_dynamics/general_dynamics/boundary_condition/eulerian_ghost_boundary.cpp) *(Nullte-Ordnung-Randkonsistenz!)*<br/>• [`eulerian_compressible_fluid_integration.hpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/CFD_Multiphysics/SPHinXsys/src/shared/particle_dynamics/fluid_dynamics/eulerian_fluid_dynamics/eulerian_compressible_fluid_integration.hpp) | **Der exakte Original-Code zu deinem Paper [`MeshingFVM_SPH_2312.03542v1.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/MeshingFVM_SPH_2312.03542v1.pdf)!** Enthält die direkte Kopplung von FVM-Randbedingungen und Eulerian-SPH. |
| **[`ECOGEN`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/CFD_Multiphysics/ECOGEN)** *(Mehrphasen, Kavitation & Stöße)* | • [`src/Models/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/CFD_Multiphysics/ECOGEN/src/Models) *(Kapila Mehrphasen- & Kavitationsmodelle)*<br/>• [`src/Eos/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/CFD_Multiphysics/ECOGEN/src/Eos) *(Stiffened Gas EOS für Wasser/Gas-Blasen)*<br/>• [`src/Relaxations/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/CFD_Multiphysics/ECOGEN/src/Relaxations) *(Druck-/Temperatur-Relaxation & Phasenwechsel)* | Perfekte Vorlage für die kompressiblen Mehrphasen-Gleichungen (Stiffened Gas EOS Gl. 17 & 33 aus deinem Blasen-Paper [`MeshingPaperBubble1-s2.0-S030193222500134X-main.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/MeshingPaperBubble1-s2.0-S030193222500134X-main.pdf)). |
| **[`OpenFOAM_base/src/fused`](file:///G:/Datein/Projects/CFDSolver/OpenFOAM_base/openfoam/src/fused/finiteVolume)** *(Fused FVM Kernels)* | • [`fusedGaussGrad.C`](file:///G:/Datein/Projects/CFDSolver/OpenFOAM_base/openfoam/src/fused/finiteVolume/fusedGaussGrad.C#L86-L109)<br/>• [`fusedGaussConvectionScheme.C`](file:///G:/Datein/Projects/CFDSolver/OpenFOAM_base/openfoam/src/fused/finiteVolume/fusedGaussConvectionScheme.C)<br/>• [`fusedGaussLaplacianScheme.C`](file:///G:/Datein/Projects/CFDSolver/OpenFOAM_base/openfoam/src/fused/finiteVolume/fusedGaussLaplacianScheme.C)<br/>• [`CuthillMcKeeRenumber.C`](file:///G:/Datein/Projects/CFDSolver/OpenFOAM_base/openfoam/src/renumber/renumberMethods/CuthillMcKeeRenumber/CuthillMcKeeRenumber.C) | Single-Pass Gather/Scatter FVM-Schleifen und Cache-Renumbering für unser `DynamicRedistributor`-Modul. |

---

## 4. Kategorie `LinearSolvers_HPC` — AMG Drucklöser & Mixed-Precision (`FP16`/`FP64`)
Ordner: [`resources/reference_spickzettel/LinearSolvers_HPC/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LinearSolvers_HPC)

| Repository | Wichtigste Bookmark-Dateien (Direkt-Links) | Wofür wir diesen Spickzettel nutzen |
| :--- | :--- | :--- |
| **[`amgcl`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LinearSolvers_HPC/amgcl)** *(Header-Only C++ AMG)* | • [`amgcl/amg.hpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LinearSolvers_HPC/amgcl/amgcl/amg.hpp) *(Kompletter AMG V-Cycle Aufbau)*<br/>• [`amgcl/coarsening/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LinearSolvers_HPC/amgcl/amgcl/coarsening) *(Smoothed Aggregation & Ruge-Stüben)*<br/>• [`amgcl/relaxation/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LinearSolvers_HPC/amgcl/amgcl/relaxation) *(SPAI0, Gauss-Seidel, ILU0, Chebyshev Glätter)*<br/>• [`amgcl/solver/bicgstab.hpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LinearSolvers_HPC/amgcl/amgcl/solver/bicgstab.hpp) & [`cg.hpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LinearSolvers_HPC/amgcl/amgcl/solver/cg.hpp) | Der mit Abstand klarste C++-Spickzettel weltweit für unseren eigenen **Algebraic Multigrid (AMG)** Druck-Poisson-Löser und unsere Fortran/C++ Krylov-Löser (CG, BiCGStab, GMRES). |
| **[`ginkgo`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LinearSolvers_HPC/ginkgo)** *(KIT Mixed-Precision HPC)* | • [`core/solver/ir.cpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LinearSolvers_HPC/ginkgo/core/solver/ir.cpp) *(Mixed-Precision Iterative Refinement!)*<br/>• [`core/solver/cb_gmres.cpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LinearSolvers_HPC/ginkgo/core/solver/cb_gmres.cpp) *(Compressed-Basis GMRES in FP16/FP32)* | Exakte Vorlage für unser **`PrecisionAddon::LowPrecisionBooster`** (äußeres Residuum in `FP64`, innerer Vorkonditionierer in `FP16`/`FP32`). |
| **[`eigen`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LinearSolvers_HPC/eigen)** *(SIMD Matrix/Vektor-Kern)* | • [`Eigen/src/Core/arch/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LinearSolvers_HPC/eigen/Eigen/src/Core/arch) *(AVX2, AVX-512, ARM NEON, SVE Paket-Mathematik)* | Spickzettel für plattformübergreifende SIMD-Vektorisierung (x86 AVX2/AVX-512 & ARM64 NEON/SVE) und kleine $3\times 3$ / $6\times 6$ Block-Invertierungen. |

---

## 5. Kategorie `Optimization_AD` — SIMP, MMA, FOSM, PSO/MIGA & Auto-Diff
Ordner: [`resources/reference_spickzettel/Optimization_AD/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/Optimization_AD) & [`OpenFOAM_base/src/optimisation`](file:///G:/Datein/Projects/CFDSolver/OpenFOAM_base/openfoam/src/optimisation/adjointOptimisation)

| Repository | Wichtigste Bookmark-Dateien (Direkt-Links) | Wofür wir diesen Spickzettel nutzen |
| :--- | :--- | :--- |
| **[`TopOpt_in_PETSc`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/Optimization_AD/TopOpt_in_PETSc)** *(DTU TopOpt Gruppe: Sigmund / Aage / Lazarov)* | • [`MMA.cc`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/Optimization_AD/TopOpt_in_PETSc/MMA.cc) & [`MMA.h`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/Optimization_AD/TopOpt_in_PETSc/MMA.h) *(700 Zeilen reines C++ MMA!)*<br/>• [`PDEFilter.cc`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/Optimization_AD/TopOpt_in_PETSc/PDEFilter.cc) *(Helmholtz-Dichtefilter)*<br/>• [`Filter.cc`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/Optimization_AD/TopOpt_in_PETSc/Filter.cc) *(Nachbarschafts- & Heaviside-Filter)*<br/>• [`TopOpt.cc`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/Optimization_AD/TopOpt_in_PETSc/TopOpt.cc) | **Juwel des Ordners:** [`MMA.cc`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/Optimization_AD/TopOpt_in_PETSc/MMA.cc) ist die offizielle, extrem saubere C++-Implementierung von Svanbergs *Method of Moving Asymptotes* für Millionen 3D-Zellen! |
| **[`nlopt`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/Optimization_AD/nlopt)** *(MIT Optimierungs-Algorithmen)* | • [`src/algs/mma/mma.c`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/Optimization_AD/nlopt/src/algs/mma/mma.c) & [`ccsa_quadratic.c`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/Optimization_AD/nlopt/src/algs/mma/ccsa_quadratic.c)<br/>• [`src/algs/neldermead/nldrmd.c`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/Optimization_AD/nlopt/src/algs/neldermead/nldrmd.c) *(Downhill Simplex!)*<br/>• [`src/algs/slsqp/slsqp.c`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/Optimization_AD/nlopt/src/algs/slsqp/slsqp.c) | Kompakte C-Implementierung des **Downhill Simplex (Nelder-Mead)** aus deinem Turbinen-Paper ([`optimization-curved-fir-tree-turbine-15.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/optimization-curved-fir-tree-turbine-15.pdf)) sowie CCSA/MMA. |
| **[`pagmo2`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/Optimization_AD/pagmo2)** *(ESA Schwarm- & Insel-Optimierung)* | • [`src/algorithms/pso.cpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/Optimization_AD/pagmo2/src/algorithms/pso.cpp) & [`pso_gen.cpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/Optimization_AD/pagmo2/src/algorithms/pso_gen.cpp) *(Particle Swarm)*<br/>• [`src/archipelago.cpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/Optimization_AD/pagmo2/src/archipelago.cpp) & [`island.cpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/Optimization_AD/pagmo2/src/island.cpp) *(Multi-Island Migration MIGA!)*<br/>• [`src/algorithms/nsga2.cpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/Optimization_AD/pagmo2/src/algorithms/nsga2.cpp) & [`cmaes.cpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/Optimization_AD/pagmo2/src/algorithms/cmaes.cpp) | Referenz für **Particle Swarm Optimization (PSO)** und das **Insel-Migrations-Modell (Multi-Island Genetic Algorithm MIGA)** mit parallelen Sub-Populationen im RAM. |
| **[`Enzyme`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/Optimization_AD/Enzyme)** *(MIT LLVM Auto-Diff)* | • [`enzyme/Enzyme/Enzyme.cpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/Optimization_AD/Enzyme/enzyme/Enzyme/Enzyme.cpp)<br/>• [`enzyme/test/Integration/ReverseMode/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/Optimization_AD/Enzyme/enzyme/test/Integration/ReverseMode) | Zeigt die exakten Funktions-Signaturen (`__enzyme_autodiff`), um unsere C++- und Fortran-Kerne vollautomatisch rückwärts zu differenzieren. |
| **[`OpenFOAM_base/adjointOptimisation`](file:///G:/Datein/Projects/CFDSolver/OpenFOAM_base/openfoam/src/optimisation/adjointOptimisation/adjoint/optimisation)** | • [`BorrvallPeterssonInterpolation.C`](file:///G:/Datein/Projects/CFDSolver/OpenFOAM_base/openfoam/src/optimisation/adjointOptimisation/adjoint/optimisation/designVariables/topODesignVariables/interpolationFunctions/BorrvallPetersson/BorrvallPeterssonInterpolation.C)<br/>• [`invBP.C` (RAMP)](file:///G:/Datein/Projects/CFDSolver/OpenFOAM_base/openfoam/src/optimisation/adjointOptimisation/adjoint/optimisation/designVariables/topODesignVariables/interpolationFunctions/invBP/invBP.C)<br/>• [`Helmholtz.C`](file:///G:/Datein/Projects/CFDSolver/OpenFOAM_base/openfoam/src/optimisation/adjointOptimisation/adjoint/optimisation/designVariables/topODesignVariables/regularisation/regularisationPDE/Helmoltz/Helmholtz.C)<br/>• [`LBFGS.C`](file:///G:/Datein/Projects/CFDSolver/OpenFOAM_base/openfoam/src/optimisation/adjointOptimisation/adjoint/optimisation/updateMethod/LBFGS/LBFGS.C) | Brinkman-Darcy-Interpolation für Strömungs-SIMP, RAMP und L-BFGS Zwei-Schleifen-Rekursion. |

---

## 6. Kategorie `Thermo_Chemistry_Physics` — Kinetik, Realgas & Steife ODEs
Ordner: [`resources/reference_spickzettel/Thermo_Chemistry_Physics/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/Thermo_Chemistry_Physics)

| Repository | Wichtigste Bookmark-Dateien (Direkt-Links) | Wofür wir diesen Spickzettel nutzen |
| :--- | :--- | :--- |
| **[`cantera`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/Thermo_Chemistry_Physics/cantera)** *(Reaktionskinetik & Katalyse)* | • [`src/kinetics/Arrhenius.cpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/Thermo_Chemistry_Physics/cantera/src/kinetics/Arrhenius.cpp) & [`Falloff.cpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/Thermo_Chemistry_Physics/cantera/src/kinetics/Falloff.cpp) *(Troe/SRI Druckabhängigkeit)*<br/>• [`src/kinetics/InterfaceKinetics.cpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/Thermo_Chemistry_Physics/cantera/src/kinetics/InterfaceKinetics.cpp) *(Heterogene Wandkatalyse / Washcoat)*<br/>• [`src/thermo/NasaPoly2.h`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/Thermo_Chemistry_Physics/cantera/include/cantera/thermo/NasaPoly2.h) *(7-Koeffizienten NASA-Polynome)*<br/>• [`src/transport/MixTransport.cpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/Thermo_Chemistry_Physics/cantera/src/transport/MixTransport.cpp) *(Maxwell-Stefan / Hirschfelder-Curtiss)* | Blaupause für unser `species_chem`- und `energy_heat`-Modul (in Modern Fortran hochvektorisiert nachgebaut!). |
| **[`CoolProp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/Thermo_Chemistry_Physics/CoolProp)** *(Realgas- & Flüssigkeits-EOS)* | • [`src/Backends/Helmholtz/HelmholtzEOSMixtureBackend.cpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/Thermo_Chemistry_Physics/CoolProp/src/Backends/Helmholtz/HelmholtzEOSMixtureBackend.cpp)<br/>• [`src/Backends/Cubics/GeneralizedCubic.cpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/Thermo_Chemistry_Physics/CoolProp/src/Backends/Cubics/GeneralizedCubic.cpp) *(Peng-Robinson / SRK)* | Exakte Realgas-Zustandsgleichungen (Peng-Robinson, Soave-Redlich-Kwong, Helmholtz-Energie) und Dampfdruckkurven für Kavitation & Phasenwechsel. |
| **[`sundials`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/Thermo_Chemistry_Physics/sundials)** *(LLNL Steife ODE-Löser)* | • [`src/cvode/cvode.c`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/Thermo_Chemistry_Physics/sundials/src/cvode/cvode.c) *(BDF Backward Differentiation Formulas für steife ODEs)*<br/>• [`src/cvode/cvode_nls.c`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/Thermo_Chemistry_Physics/sundials/src/cvode/cvode_nls.c) *(Nichtlineare Newton-Iteration mit Jacobi-Matrix)* | Vorlage für unseren zelllokalen Fortran-Chemie- und Batterie-Thermal-Runaway-Integrator mit variabler Ordnung und Schrittweitensteuerung. |

---

## 7. Kategorie `papers` — Die Schlüsselpublikationen & Dissertationen im Direktzugriff
Ordner: [`resources/papers/`](file:///G:/Datein/Projects/CFDSolver/resources/papers) (Vollständige mathematische Auswertung in [`literature_survey_2026.md`](file:///G:/Datein/Projects/CFDSolver/resources/papers/literature_survey_2026.md))

1. **Graph-FVM & Impliziter Druck-Adjoint:** [`Meshing_FVM_DiFVM_2603.15920v1.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/Meshing_FVM_DiFVM_2603.15920v1.pdf) *(Du et al., 2026)*
2. **Eulerian SPH-FVM Randkonsistenz & HLLC:** [`MeshingFVM_SPH_2312.03542v1.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/MeshingFVM_SPH_2312.03542v1.pdf) *(Wang, Haidn, Hu – TU München)*
3. **Adaptive SPH-FVM Kopplung (`OPMIS`) für Mehrphasen-Blasen:** [`MeshingPaperBubble1-s2.0-S030193222500134X-main.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/MeshingPaperBubble1-s2.0-S030193222500134X-main.pdf) *(Zhang et al., 2025)*
4. **Thermo-Fluid SIMP, Brinkman & AD:** [`thesis_Elisabetta_Chimisso.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/thesis_Elisabetta_Chimisso.pdf) *(Chimisso, Politecnico di Milano)*
5. **Generalisierte FOSM Robuste Optimierung & KS-Aggregation:** [`ArbitraryFunctionOptimization_s00158-023-03540-w.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/ArbitraryFunctionOptimization_s00158-023-03540-w.pdf) *(Kranz, Lüdeker, Kriegesmann – TU Hamburg, 2023)*
6. **Level-Set Topologieoptimierung via Jacobi-Transformation:** [`Optimization_LevelSetMethod_AIAA-2010-2842-327.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/Optimization_LevelSetMethod_AIAA-2010-2842-327.pdf) *(James & Martins, 2010)*
7. **Zweistufige Globale (MIGA) + Lokale (Downhill Simplex) Optimierung:** [`optimization-curved-fir-tree-turbine-15.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/optimization-curved-fir-tree-turbine-15.pdf) *(Tan et al.)*
8. **Combinatorial Meshing, ASP-optimierte Super Elements ($\min SJ \ge 0.302$), Rohteil-Precursor-Mesh & Top-Down Entity Mapping:** [`SuperElements_Db_115554.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/SuperElements_Db_115554.pdf) *(H. Stromberg, Diss. D 104, TU Clausthal, 2023 — **Inzidenztabellen aller 23 Hex-, 5 Tet-, 13 Prism- & 12 Pyr-Super-Elemente in Anhang B & C, S. 121–159!**)*
9. **Next-Gen 3D-Meshing-Bibliothek (Abschnitt 9 in [`literature_survey_2026.md`](file:///G:/Datein/Projects/CFDSolver/resources/papers/literature_survey_2026.md#L175)):**
   * [`VoroCrust_1902.08767v3.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/VoroCrust_1902.08767v3.pdf) *(Ungeclipptes Voronoi-Meshing mit $\mathbf{k}_f \equiv \mathbf{0}$)*
   * [`FastTetrahedralMeshing_1908.03581v2.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/FastTetrahedralMeshing_1908.03581v2.pdf) *(fTetWild $\epsilon$-Envelope & Conformal AMIPS)*
   * [`CutCell_Meshing2308.16332v2.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/CutCell_Meshing2308.16332v2.pdf) *(Berger & Giuliani 2024: Provably Stable WSRD Cut-Cells)*
   * [`WallShearStress_pointCloud_Meshing_2609.24069v1.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/WallShearStress_pointCloud_Meshing_2609.24069v1.pdf) *(Jaiswal & Hsu 2026: Unsymmetrische Nitsche-WSS + 3-Ring-Rekonstruktion)*
   * [`Meshing_ErrorCorrection_contmesh.part1.final.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/Meshing_ErrorCorrection_contmesh.part1.final.pdf), [`Error_Estimators1-s2.0-S0045793021003601-main.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/Error_Estimators1-s2.0-S0045793021003601-main.pdf) & [`ErrorCorrection_Meshing1712.00693v1.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/ErrorCorrection_Meshing1712.00693v1.pdf) *(Continuous Mesh Framework, Fidkowski Entropie-Adjoint & DWR)*
   * [`Boundarylayer_Collision_1901.00992v1.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/Boundarylayer_Collision_1901.00992v1.pdf) *(Marcon et al. 2019 & Loseille/Löhner 2013: Kollisionsfreie Grenzschicht-Extrusion)*
   * [`Moving_Mesh_2006.14051v1.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/Moving_Mesh_2006.14051v1.pdf), [`MovingMesh_Morphing_2610.08880v1.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/MovingMesh_Morphing_2610.08880v1.pdf), [`Moving_Mesh_2407.00382v4.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/Moving_Mesh_2407.00382v4.pdf) & [`VoroMesh_WatertightSurfaceMesh_2308.14616v1.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/VoroMesh_WatertightSurfaceMesh_2308.14616v1.pdf) *(TINE, JamTet, UM2N & VoroMesh)*
10. **Erweiterungs-Paket (Stand 2026-11-11: GPU-Voronoi, Diff-Voronoi, B-Rep-Invarianten, Diff-CAD, Monolithic FSI & Solid-FVM):**
   * [`Continuous_Mesh_Framework_Part_II_Validations_and_.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/Continuous_Mesh_Framework_Part_II_Validations_and_.pdf) *(Loseille & Alauzet 2011, SINUM: Optimale $L^p$-Metrik $\mathcal{M}_{L^p}$ Gl. 2.10, $P_2$-Kantenrekonstruktion & Multiskalen-Adaption)*
   * [`VoronoiDiagrams_2404.18629v1.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/VoronoiDiagrams_2404.18629v1.pdf) *(Numerow et al., SIGGRAPH 2024: Analytische 1. & 2. Ableitungen $\frac{\partial \mathbf{x}_c}{\partial \mathbf{c}}, \frac{\partial^2 \mathbf{x}_c}{\partial \mathbf{c}^2}$ von 3D Restricted-Power-Diagrammen über Topologie-Flips)*
   * [`MeshlessVoronoiOnGPU_3272127.3275092.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/MeshlessVoronoiOnGPU_3272127.3275092.pdf) *(Ray, Sokolov, Lefebvre, Lévy, SIGGRAPH Asia 2018: Duales 3D-Voronoi-Clipping `int3 T[96]` + `float4 P[64]` im GPU Shared Memory, 10 Mio. Zellen in 800 ms)*
   * [`DiscreteGCL_1709.04788v4.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/DiscreteGCL_1709.04788v4.pdf) *(Skopenkov 2023: Exakte diskrete Erhaltungssätze $\partial T = 0$, $\delta\delta = 0$ & RK-/BDF2-DGCL Swept-Volume-Konsistenz $\dot{V}_i = \sum_f \dot{V}_f$)*
   * [`Demirdzic-2022-Symmetryplaneboundaryconditionsforcell-centeredfinite-volumecontinuummechanics.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/Demirdzic-2022-Symmetryplaneboundaryconditionsforcell-centeredfinite-volumecontinuummechanics.pdf) *(Demirdžić & Cardiff 2022: Householder-Symmetrie-Randbedingungen $\mathbf{R} = \mathbf{I} - 2\mathbf{n}\otimes\mathbf{n}$ für Vektoren & Tensoren 2. Stufe in CC-FVM mit exakt verschwindender Cross-Diffusion)*
   * [`FSI_Monolithic_2505.22920v1.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/FSI_Monolithic_2505.22920v1.pdf) *(Prajapati, Fakhreddine, Mahesh 2025: Monolithische Euler'sche 3D-FSI mit geometrischem VOF/PLIC, Oldroyd-Transport von $\mathbf{B} = \mathbf{F}\mathbf{F}^T$, WENO-Z & Fluid-Reset $\mathbf{B}=\mathbf{I}$)*
   * [`CADWatertightFineMeshing_2604.02141v1.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/CADWatertightFineMeshing_2604.02141v1.pdf) *(Zhou, Zint, Panozzo, Schneider, April 2026: Topology-First B-Rep Meshing — verwirft kaputte 2D-$(u,v)$-Trimmkurven, bettet 3D-Loops per Dijkstra ein und vernäht Nachbarflächen über 1D-$t$-Parameter-Vereinigung 100 % wasserdicht)*
   * [`Differtialble3DCAD_2110.01182v1.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/Differtialble3DCAD_2110.01182v1.pdf) *(Cascaval, Schulz et al., SIGGRAPH Asia 2021: Kompilierter differenzierbarer CAD-DAG $\nabla\mathcal{F}(P) = \frac{\partial \mathbf{x}_{\text{surf}}}{\partial \boldsymbol{\theta}_{\text{CAD}}}$ mit automatischen Gültigkeitsschranken $g_m(P) \ge 0$)*
11. **Coupled-Solver- & STEP-NURBS-Adjoint-Paket (Stand 2026-11-21 — [`literature_survey_2026.md` §9.18–§9.21](file:///G:/Datein/Projects/CFDSolver/resources/papers/literature_survey_2026.md#L536)):**
   * [`coupledMFRSteadyIncFoam-Final.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/coupledMFRSteadyIncFoam-Final.pdf) *(Mangani, Buchmayr & Darwish 2014: Voll-impliziter $4\times 4$ Block-Coupled $(\mathbf{u}, p)$ FVM-Löser mit zentrifugalkraftfreier MRF-Formulierung, schiefsymmetrischem Coriolis-Block, Moving-Wall Tangentialprojektion $\mathbf{I}-\mathbf{n}_b\otimes\mathbf{n}_b$, $4\times 4$-Rodrigues-Rotation $\mathbf{T}_{NB}$ und direkter Sub-Face-AMI-Kopplung $\implies 6.1\times\text{–}35.1\times$ schneller als SIMPLE)*
   * [`Coupled_Solver_1-s2.0-S0045793023002207-main.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/Coupled_Solver_1-s2.0-S0045793023002207-main.pdf) *(El Ouafa, Vincent, Le Chenadec & Trouette 2023, Computers & Fluids 265: Massiv-paralleler monolithischer Zweiphasen-Löser bis 1,1 Mrd. Zellen mit Ordnung-0 Block-Gauss-Seidel, variabel-dichtem/viskosem Two-Phase PCD Schur-Vorkonditionierer $\hat{S}_{PCD}^{-1}$ und $\text{BiCGStab}(2)$ für $\rho_2/\rho_1 = \mu_2/\mu_1 = 10^6$)*
   * [`CoupledSolver_RWTH_1010342.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/CoupledSolver_RWTH_1010342.pdf) *(Orland, Nista, Kocher, Vanvinckenroye, Pitsch & Terboven, RWTH Aachen, HPC Asia 2025: `AIxeleratorService` für Zero-Copy C++ SPMD-Kopplung reaktiver CFD-Solver mit GPU-C-API-Inferenz `LibTorch`/`TF_SessionRun`/`ONNX` $\implies 3.5\times\text{–}9.6\times$ schneller als MPMD-Python)*
   * [`CAD_Optimization_1-s2.0-S0045793011000508-main.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/CAD_Optimization_1-s2.0-S0045793011000508-main.pdf) *(Yu, Müller, Jones & Christakopoulos 2011, Computers & Fluids 46: Direkte STEP B-Rep NURBS-Kontrollpunkt-Formoptimierung mit hybrider Reverse-FVM/Forward-NURBS-AD-Kettenregel $\frac{\partial \mathbf{X}_s}{\partial \mathbf{P}_{i,j}} = R_{i,j}(u,v)\mathbf{I}_3$ in 0,24 s)*
12. **Next-Gen GPU-Vorkonditionierer, Struktur-/Entropieerhaltende High-Order-FVM, Harmonic Balance, Zweiphasen-Helmholtz-Akustik & AI-Beschleuniger (Stand 2026-11-29 — [`literature_survey_2026.md` §11](file:///G:/Datein/Projects/CFDSolver/resources/papers/literature_survey_2026.md#L732)):**
   * [`GPU_Preconditioner_ISAI_2611.00552v2.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/GPU_Preconditioner_ISAI_2611.00552v2.pdf) *(Dargaville & Pain, Nov. 2026: GPU-Dreieckslöser-Ersatz für ILU(0)/ILU(1) — zeilenunabhängiges `ISAI(0)` $\mathbf{M}(j,\mathcal{J})\mathbf{T}(\mathcal{J},\mathcal{J})=\mathbf{I}(j,\mathcal{J})$ mit $4.5\times\text{–}6.8\times$ Speedup vs. `hipSPARSE`, speicherfreie Newton-Basis GMRES-Polynome $q_6(\mathbf{T})$ und `DIAG_DOM` CF-Splitting $r_{\text{dd}}(i) < \tau$)*
   * [`GPU_MatrixFree_FAS_2510.11152v1.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/GPU_MatrixFree_FAS_2510.11152v1.pdf) *(Meng, Tang, Wise & Guo, Okt. 2025: Matrix-Free FAS-Multigrid mit verzweigungsfreiem 8-Paritäts-`X-MCGS`-Glätter für reguläre Hex-Blöcke und dynamischer 15$\to$8-Array-Wiederverwendung $\implies$ $512^3$ Navier-Stokes auf 1 GPU in 23,5 GB VRAM, 20–30 % schneller)*
   * [`GPU_NeuralH2_Precond_2605.13343v3.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/GPU_NeuralH2_Precond_2605.13343v3.pdf) *(Osborne, Guo, Owens & Matusik, MIT, Sep. 2026: Garantiert SPD $\mathcal{H}^2$-Matrix-Vorkonditionierer $\mathbf{M}=\mathbf{H}^T\mathbf{H}$ auf 3D-Morton-Blättern mit Truncated-Kaporin-Konditionszahl-Loss $\implies$ $\kappa: 611\to 42$, ideal als AMG/FAS-Grobgitter-Löser für $N_c \le 3\,600$ in 1,5–4,8 ms)*
   * [`FVM_eMOOD_HighOrder_2610.20133v1.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/FVM_eMOOD_HighOrder_2610.20133v1.pdf) *(Umiński, Tsoutsanis, Al-Shabab & Dawes, Okt. 2026: Halo-freier zelllokaler Entropieproduktions-Stoßsensor $\Delta s_i\cdot\bar{h} > \beta$ + 2-Pass `MOOD-CWENO`-Hybrid auf unstrukturierten 3D-Polyedern $\implies$ 75 % weniger geflaggte Zellen, 20–27 % schneller als volles CWENO5)*
   * [`FVM_AllMach_StructurePreserving_2604.21906v2.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/FVM_AllMach_StructurePreserving_2604.21906v2.pdf) *(Bernardelli, Gaburro & Dumbser, Nov. 2026: Asymptotik- & strukturerhaltendes semi-implizites All-Mach-FVM mit MPV-Drucksplitting $p = p_0 + p'$, Casulli-Zanolli skalarer Druckwellengleichung und maschinengenauem $\nabla\cdot\mathbf{u}=0, \nabla\cdot\mathbf{B}=0, \nabla\times\mathbf{A}=\mathbf{0}$ bis $Ma = 10^{-5}$)*
   * [`FVM_KEP_EntropyStable_2505.13374v1.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/FVM_KEP_EntropyStable_2505.13374v1.pdf) *(Bahuguna, Kolluru & Rao, Mai 2025: `log`/`exp`-freier `ECKEP + HES` Zweipunkt-Fluss — exakte KEP + Tadmor-Entropieerhaltung nur über arithmetische Mittel + skalaren Energie-Lagrange-Multiplikator $\alpha_3$, quadratischer Entropie-Distanz-Sensor & karbunkelfrei bis Mach 20)*
   * [`Solver_HarmonicBalance_2605.03479v2.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/Solver_HarmonicBalance_2605.03479v2.pdf) *(Zhu, Wu, Wei & Kun Xu, Okt. 2026: Nicht-intrusiver Source-Separated Time-Spectral / Harmonic-Balance-FVM-Löser mit reell-schiefsymmetrischer Differenziermatrix $E_{nm}$ rein auf Zellresiduums-Ebene $\implies 8.3\times\text{–}14\times+$ Speedup für periodische Strömungen ohne Eingriff in Face-Flux-Kerne)*
   * [`Acoustics_HelmholtzPML_2610.14057v1.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/Acoustics_HelmholtzPML_2610.14057v1.pdf) *(Xu, Liu, Bothe & Maric, TU Darmstadt, Okt. 2026: `acousticHelmholtzFoam` — unstrukturierter Polyeder-FVM Frequenzbereichs-Akustiklöser als reelles $2\times 2$-Blocksystem $(P_{re}, P_{im})$ mit kartesischer PML und geometrischer PLIC-Dichtemittelung über $1000:1$ Luft-Wasser-Grenzflächen + Strahlungskraft $\mathbf{F}_{\text{rad}}$)*
   * [`AI_WarmStart_TransolverRANS_2611.01240v1.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/AI_WarmStart_TransolverRANS_2611.01240v1.pdf) *(Zafar, Abuhanieh & Yiğit, Okt. 2026: `AdaLN-Transolver` für gelernte 3D-RANS-Warm-Starts inkl. positivitätsgarantiertem Shifted-Log-Turbulenz-Encoding $(\tilde{\nu}, k, \omega)$ & $\mathcal{O}(N)$ Chunked-Slice-Inferenz $\implies 2.2\times\text{–}5.1\times$ weniger RANS-Iterationen auf NASA CRM & DLR-F6, Break-Even ab $K^*\approx 4\text{–}11$ Läufen)*
   * [`AI_Poisson_BATransolver_2605.25786v2.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/AI_Poisson_BATransolver_2605.25786v2.pdf) *(Zeng et al., KDD 2026 / Nov. 2026: `NPSolver` — Boundary-Aware Transolver mit getrennten Innen-/Rand-Slice-Tokens und labelfreier Detached-PCG Iterative Physics Supervision $\|\hat{\mathbf{u}} - \operatorname{sg}(F_K(\hat{\mathbf{u}}))\|_2^2$ statt schlecht konditioniertem PDE-Residuum $\implies 79.6\%\to 8.17\%$ Fehler)*
   * [`AI_Surrogate_GLOBE_2511.15856v4.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/AI_Surrogate_GLOBE_2511.15856v4.pdf) *(Peter Sharpe, MIT / NVIDIA, NeurIPS 2026: `GLOBE` — 117k-Parameter $E(3)$-äquivarianter Randintegral-Green-Kernel-Surrogatlöser mit Buckingham-$\Pi$-Entdimensionalisierung, Padé-$[2/2]$-MLPs und Morton-Barnes-Hut-Baum $\implies 48\times\text{–}200\times$ kleinerer MSE auf AirFRANS, funktioniert direkt auf rohen/nicht-wasserdichten CAD-Dreiecksnetzen vor dem Volumen-Meshing!)*
13. **Next-Gen MPI-Cluster-Skalierung & Zero-Copy / GPU-IPC-Paket (Stand 2026-12-14 — [`literature_survey_2026.md` §12](file:///G:/Datein/Projects/CFDSolver/resources/papers/literature_survey_2026.md#L789)):**
   * [`MPI_Partitioned_Stencil_2508.13370v1.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/MPI_Partitioned_Stencil_2508.13370v1.pdf) *(Collom, Burmark, Pearce & Bienz, Aug. 2025 / IEEE HPEC: MPI-4.0 Persistent (`MPI_Send_init`) & Partitioned (`MPI_Psend_init`, `MPI_Pready`) Halo-Kommunikation $\implies$ bis zu **+37 % (Persistent)** und **+68 % (Partitioned)** Speedup vs. `MPI_Isend`/`MPI_Irecv` — passt 1:1 auf unser 4-Quadranten `Seg2`/`Seg3` 2-Stufen-Halo!)*
   * [`MPI_GPUInitiated_GICC_2604.22126v1.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/MPI_GPUInitiated_GICC_2604.22126v1.pdf) *(Shan, Araya-Polo & Chapman, Apr. 2026: `GICC` — GPU-initiierte RDMA-Doorbell-Kommunikation über Deferred Work Queues + Double-Buffered Stage-Ahead ohne Host-Roundtrip $\implies$ bis zu **229×** geringere Koordinationslatenz auf Slingshot, **1.95×** geringere Put-Latenz als `NVSHMEM` auf InfiniBand; klassisches GPU-aware MPI kostet >52 % mehr Kommunikationszeit auf 64 GCDs)*
   * [`MPI_TripleOverlap_Krylov_2610.25058v2.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/MPI_TripleOverlap_Krylov_2610.25058v2.pdf) *(Ekmekçibaşı, Trotter, Langguth, Cai & Unat, Nov. 2026 / SC26: **3-Stream Triple-Overlap** für `Pipe-PCG` & `Pipe-BiCGStab` — überlappt gleichzeitig kollektives `Allreduce`, unregelmäßiges P2P-Halo-SpMV und lokales GPU-Compute $\implies$ **1.33× (H100)** / **1.30× (BiCGStab)** vs. 2-Stream-NCCL & bis zu **3.27× vs. PETSc** bis 512 GPUs)*
   * [`MPI_LowSync_AMG_2512.09642v1.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/MPI_LowSync_AMG_2512.09642v1.pdf) *(Thomas & D'Ambra, Dez. 2025: Synchronisationsarmes Forward Gauss-Seidel (`FGS`) als AMG-Grobgitterlöser & Orthogonalisierer für $s$-step Chebyshev-CG — vermeidet dichtes Grobgitter-Allgather/LU und skaliert schwach bis **>700 Mio. Unbekannte** auf 64 GPUs)*
   * [`MPI_TopologyBalance_CRUX_2608.30080v1.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/MPI_TopologyBalance_CRUX_2608.30080v1.pdf) *(Liska & Crozier, Aug. 2026: `CRUX` — topologiebewusster dynamischer Lastbalancierer für GPU-Cluster-CFD statt skalarer Hilbert/Morton-SFC; berücksichtigt heterogene Zellkosten (Substepping, Chemie, Wandmodelle) & asymmetrische GPU/NVLink/NIC-Bandbreiten bis **5.400 GPUs** auf Frontier/Aurora)*
   * [`MPI_MatrixRepartition_GPUCFD_2510.08536v1.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/MPI_MatrixRepartition_GPUCFD_2510.08536v1.pdf) *(Olenik, Koch & Anzt, Okt. 2025, OpenFOAM + Ginkgo: Matrix-Repartitionierung über `MPI_Comm_split` ($n_{\text{CPU}} \to n_{\text{GPU}} = n_{\text{CPU}}/\alpha$) mit vorberechneter Update-Map $\mathbf{U}$ & LDU$\to$COO-Permutation $\mathbf{P}$ $\implies$ bis zu **10× Speedup**, eliminiert **140×** GPU-Oversubscription-Einbruch auf **250 Mio. Zellen / 64 A100**)*
   * [`IPC_MultiPath_CUDAGraphs_2604.22228v2.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/IPC_MultiPath_CUDAGraphs_2604.22228v2.pdf) *(Sojoodi, Temucin, Baratisedeh, Sharifian & Afsahi, Apr. 2026: Intra-Node **Multi-Path GPU-IPC** — kombiniert direktes `UCT::CUDA-IPC` (`cudaIpcGetMemHandle`/NVLink) und Host-PCIe-Pfade in einem einzigen **CUDA Graph** $\implies$ bis zu **2.95× Bandbreite** vs. Single-Path CUDA-IPC für lokale Multi-GPU-Halos & Cross-Process GPU-Streaming)*
   * [`IPC_ZeroCopy_Agnocast_2506.16882v1.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/IPC_ZeroCopy_Agnocast_2506.16882v1.pdf) *(Ishikawa-Aso & Kato, Juni 2025 / IEEE ISORC: `Agnocast` — echtes Zero-Copy Shared-Memory Pub/Sub-IPC für **variabel große / unsized Payloads** mit absturzsicherer Ownership-Rückgewinnung $\implies$ konstanter IPC-Overhead unabhängig von der Feldgröße, **-16 %** mittlere & **-25 %** Worst-Case-Latenz — direkte Weiterentwicklung für unseren `shm_ring.rs`)*

---

## 7b. Kategorie `LMArena` — Die besten Mesher- & Solver-Spickzettel (`LMArena/Mesher/` & `LMArena/Solver/`)
Ordner: [`resources/reference_spickzettel/LMArena/Mesher/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Mesher) & [`resources/reference_spickzettel/LMArena/Solver/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver)

| Spickzettel / Modell | Bewertung | Wichtigste Bookmark-Dateien (Direkt-Links) | Wofür wir diesen Spickzettel nutzen |
| :--- | :---: | :--- | :--- |
| **[`MesherAndSolverSol61Max`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Mesher/MesherAndSolverSol61Max)** *(GPT-6 Sol / Sol 6.1 Max: „continuum“)* | ⭐⭐⭐⭐⭐ **(5.0/5)** | • [`face_geometry.hpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Mesher/MesherAndSolverSol61Max/src/snippets/face_geometry.hpp) *(Linear-exakter Ebenen-Schnitt $\beta_f$ + `FaceClass::invalid`)*<br/>• [`face_layout.hpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Mesher/MesherAndSolverSol61Max/src/snippets/face_layout.hpp) *(6-Range `FaceRanges`, `CorrectionSoA`, `CellFaceCSR`)*<br/>• [`base_coefficients.cu`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Mesher/MesherAndSolverSol61Max/src/snippets/base_coefficients.cu), [`correction_flux.cu`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Mesher/MesherAndSolverSol61Max/src/snippets/correction_flux.cu) & [`gather_residual.cu`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Mesher/MesherAndSolverSol61Max/src/snippets/gather_residual.cu)<br/>• [`halo_schedule.cpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Mesher/MesherAndSolverSol61Max/src/snippets/halo_schedule.cpp) *(2-Stufen MPI/CUDA Halo-Schedule `halo_phi` + `halo_grad`)*<br/>• [`reference_test.cpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Mesher/MesherAndSolverSol61Max/src/snippets/reference_test.cpp) & [`notebook.ts`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Mesher/MesherAndSolverSol61Max/src/data/notebook.ts) *(10-Punkte HPC-Vertrag)* | **Goldstandard für unseren GPU-FVM-Kern:** Kompilierte und getestete C++20/CUDA-Referenz, die 3 kritische Bugs in naiven 2-Klassen-Solvern behebt (`base-all` auf allen 4 Segmenten, 2-Stufen-Halo für Nachbar-Gradienten $(\nabla\phi)_N$ und atomikfreies `CellFaceCSR`-Gather ohne Ghost-Row-Korruption). |
| **[`SolverGemini4ArgonHighCUDA.md`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/SolverGemini4ArgonHighCUDA.md)** *(Gemini 4 Argon High)* | ⭐⭐⭐⭐⭐ **(5.0/5)** | • [`SolverGemini4ArgonHighCUDA.md#L17-L200`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/SolverGemini4ArgonHighCUDA.md#L17-L200) *(4-Quadranten CUDA-Kerne + 6%-`MeshCorrectionSoA`)*<br/>• [`SolverGemini4ArgonHighCUDA.md#L204-L244`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/SolverGemini4ArgonHighCUDA.md#L204-L244) *(6 kritische Numerik- & GPU/Enzyme-AD-Optimierungen)* | **Direkte CUDA-Vorlage für unseren 4-Quadranten-Dispatcher:** Zeigt den kompakten 6%-Offset-Trick (`seg3_corr_offset`), gradientenfreie Upwind-Deferred-Correction in Klasse 0, Continuity-Diagonalkorrektur, Vermeidung der 24-Byte-`double3`-Falle sowie Schutz gegen Warp-Atomic-Stau in LLVM Enzyme Reverse-Mode AD. |
| **[`Fable52HighChemSolver`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Fable52HighChemSolver)** *(Fable 5.2 High)* | ⭐⭐⭐⭐½ **(4.5/5)** | • [`src/data/solvers.ts`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Fable52HighChemSolver/src/data/solvers.ts) *(13 Solver, Kernels & Coupler von $10^{-10}\,\text{m}$ bis $10^{3}\,\text{m}$)*<br/>• [`src/data/stacks.ts`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Fable52HighChemSolver/src/data/stacks.ts) *(3 Multiskalen-Kopplungs-Stacks)*<br/>• [`src/components/Speed.tsx`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Fable52HighChemSolver/src/components/Speed.tsx) *(6 Performance-Hebel für reaktive Strömungen)*<br/>• [`src/components/Language.tsx`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Fable52HighChemSolver/src/components/Language.tsx) *(C++ Solver + Rust `cxx`/`diffsol`/`faer` Bridge)*<br/>• [`src/lib/scale.ts`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Fable52HighChemSolver/src/lib/scale.ts) *(13-Dekaden Log-Skala & `gradientWindow`)* | **Architektur- & UI-Blaupause für Multiskalen-Chemie (`Å → m`):** Trennt sauber Solver, Kinetik-Kerne (`Cantera`, `TChem`, `PelePhysics` AoT-Codegen) und Coupler (`preCICE`), definiert die 6 Speed-Hebel (Operator-Splitting, AoT-Jacobians, AMR) und die C++/Rust-`cxx`-Brücke. |
| **[`MesherAndSolverStep5Preview`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Mesher/MesherAndSolverStep5Preview)** *(Step 5 Preview: „MESHFORGE“)* | ⭐⭐⭐⭐☆ **(4.1/5)** | • [`src/data/content.ts`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Mesher/MesherAndSolverStep5Preview/src/data/content.ts#L225-L435) *(Direct CSR Indexing, `pilot_metric_kernel`, Enzyme Seed-Morphing + CAD-Tangentialprojektion)*<br/>• [`src/components/MeshErrorMapSection.tsx`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Mesher/MesherAndSolverStep5Preview/src/components/MeshErrorMapSection.tsx) *(Interaktiver 4-Segment-Explorer & VRAM-Modell)*<br/>• [`src/components/ScalingSection.tsx`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Mesher/MesherAndSolverStep5Preview/src/components/ScalingSection.tsx) *(Hilbert-SFC Partitionierer & $s$-step Krylov Skalierungsmodell)* | **Starkes Ideen- & Cockpit-UI-Vorbild:** Liefert den $128^3$ Pilot-LBM Sizing-Kernel (`pilot_metric_kernel`), die tangentiale CAD-Wandprojektion $(\mathbf{I}-\mathbf{n}\mathbf{n}^T)\nabla J$ für differenzierbares Voronoi-Seed-Morphing und interaktive Visualisierungen für unser Frontend (immer kombiniert mit den 3 Bugfixes aus `Sol61Max`!). |
| **[`BlackglasIChemSugg.txt`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/BlackglasIChemSugg.txt)**, **[`ChatGPTSol61SearchMaxChemSugg.txt`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/ChatGPTSol61SearchMaxChemSugg.txt)** & **[`Mistral4LargeChemSolverSugg.txt`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Mistral4LargeChemSolverSugg.txt)** | ⭐⭐⭐⭐ **(4.0/5)** / ⭐⭐⭐ | • [`BlackglasIChemSugg.txt#L61-L150`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/BlackglasIChemSugg.txt#L61-L150) *(DLBFoam 10× Speedup, Analytische Sparse-Jacobians 100× Speedup, DeepFlame, EBIdnsFoam, MUI)*<br/>• [`ChatGPTSol61SearchMaxChemSugg.txt#L23-L28`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/ChatGPTSol61SearchMaxChemSugg.txt#L23-L28) *(Sparse Preconditioned Cantera/SUNDIALS & Rust `diffsol`)* | Liefert die entscheidenden Literatur-Benchmarks für unser `species_chem`-Modul (**DLBFoam** dynamisches Lastbalancing steifer Chemie-Zellen, **100× Speedup** durch analytische dünnbesetzte Jacobi-Matrizen sowie Validierungsfälle **Sandia Flame D** & **ECN Spray A**). |
| **[`SolverSIMPLEPISOChatGPT6SolMax`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/SolverSIMPLEPISOChatGPT6SolMax)** *(ChatGPT 6 Sol Max: „continuum“)* | ⭐⭐⭐⭐⭐ **(5.0/5)** | • [`continuum.hpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/SolverSIMPLEPISOChatGPT6SolMax/native/include/continuum.hpp) *(Rhie-Chow, SIMPLE/PISO Re-Projektion & echte 6%-`CorrectionSoA`)*<br/>• [`linear.hpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/SolverSIMPLEPISOChatGPT6SolMax/native/include/linear.hpp) *(Knuth-Hash PMIS, Norm-skaliertes FP32-AMG & $\eta_{\text{round}}$-Floor)*<br/>• [`adjoint.hpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/SolverSIMPLEPISOChatGPT6SolMax/native/include/adjoint.hpp) & [`enzyme_bridge.cpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/SolverSIMPLEPISOChatGPT6SolMax/native/enzyme_bridge.cpp) *(Gekoppelter 3D Rhie-Chow/Brinkman Dual-IFT-Adjoint + CAD-Kettenregel)*<br/>• [`chemistry.hpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/SolverSIMPLEPISOChatGPT6SolMax/native/include/chemistry.hpp), [`continuum_cuda.cu`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/SolverSIMPLEPISOChatGPT6SolMax/native/cuda/continuum_cuda.cu), [`generate_mechanism.py`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/SolverSIMPLEPISOChatGPT6SolMax/native/tools/generate_mechanism.py) & [`verify.cpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/SolverSIMPLEPISOChatGPT6SolMax/native/tests/verify.cpp) | **Goldstandard für den nativen C++20/CUDA-Solver & Adjoint-Kern:** Mit `g++ -std=c++20 -O2` kompiliert und verifiziert (`massError = 2.35e-14`, `pisoMassError = 0`, `fdError = 1.27e-9`, `cadError = 6.66e-12`). Enthält echten Python-AoT-Code-Generator (`chain.json` $\to$ `chain_abc.hpp`), CUDA-12 `cub::DeviceSelect::Flagged` + `cudaMallocAsync` Compaction und den gekoppelten Rhie-Chow-Adjoint. |
| **[`KimiK31ProMaxSolverFVM.txt`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/KimiK31ProMaxSolverFVM.txt)** *(Kimi K3.1 Pro Max: „CONTINUUM_CABI“)* | ⭐⭐⭐⭐⭐ **(4.9/5)** | • [`KimiK31ProMaxSolverFVM.txt#L670-L1031`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/KimiK31ProMaxSolverFVM.txt#L670-L1031) & [`#L4005-L4084`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/KimiK31ProMaxSolverFVM.txt#L4005-L4084) *(2D/3D SIMPLE/PISO/PIMPLE + Monolithischer $4N\times 4N$ `(u,v,p,h)` Block-Löser)*<br/>• [`KimiK31ProMaxSolverFVM.txt#L1264-L1300`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/KimiK31ProMaxSolverFVM.txt#L1264-L1300) & [`#L4605-L4644`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/KimiK31ProMaxSolverFVM.txt#L4605-L4644) *(Exakte variabel-$c_p(Y)$ Temperatur-Jacobi-Zeile + C++20 AoT Sparse-Emitter)*<br/>• [`KimiK31ProMaxSolverFVM.txt#L1375-L1402`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/KimiK31ProMaxSolverFVM.txt#L1375-L1402) *(Rhie-Chow-Mobilitäts-Adjoint & 3D CAD `boundary_geometry_seed`)*<br/>• [`KimiK31ProMaxSolverFVM.txt#L1587-L1600`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/KimiK31ProMaxSolverFVM.txt#L1587-L1600) *(32-Zellen Shared-Memory GPU Work-Stealing)* | **Co-Goldstandard für monolithische Kopplung, Thermo-Chemie-Jacobians & 3D-CAD-Rand-Seeds:** Liefert die geschlossene Formel `boundary_geometry_seed` ($\partial Q/\partial\mathbf{x}_f, \partial Q/\partial\mathbf{S}_f$), die Quotientenregel für temperaturabhängige Mischungs-$c_p(\mathbf{Y})$ in der Energie-Jacobi-Zeile und 32-Zellen-Shared-Memory-Tile-Stealing auf der GPU. |
| **[`Mistral4LargeAdjointSolver`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Mistral4LargeAdjointSolver)** *(Mistral 4 Large)* | ⭐⭐⭐⭐☆ **(4.2/5)** | • [`cpp/tests/verification.cpp#L404-L520`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Mistral4LargeAdjointSolver/cpp/tests/verification.cpp#L404-L520) *(Complex-Step $h=10^{-30}$ Adjoint-Verifikation auf $7.28\times 10^{-12}$!)*<br/>• [`cpp/include/chem/chemistry.hpp#L173-L323`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Mistral4LargeAdjointSolver/cpp/include/chem/chemistry.hpp#L173-L323) *(2-Stage L-stabile Rosenbrock-W `ROS2` + Matrix-Exponential `expm_dense`)*<br/>• [`cpp/include/linalg/krylov.hpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Mistral4LargeAdjointSolver/cpp/include/linalg/krylov.hpp) *(PCG, BiCGStab, FGMRES(30) & FP32 Iterative Refinement)* | **Referenz für Complex-Step-Taylor-Tests & Matrix-Exponential-Benchmarks:** Beweist mit $h_{\text{cs}} = 10^{-30}$ ($\operatorname{Im}(J(\gamma + i h_{\text{cs}}))/h_{\text{cs}}$) komplett auslöschungsfreie Adjoint-Verifikation (22/22 C++20-Tests grün in `run_output.txt`). |
| **[`SolverSIMPLEPISOGemini38FlashHigh`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/SolverSIMPLEPISOGemini38FlashHigh)** *(Gemini 3.8 Flash High: „Aero-Continuum“)* | ⭐⭐⭐⭐☆ **(4.0/5)** | • [`cpp_engine/cabi_span.hpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/SolverSIMPLEPISOGemini38FlashHigh/cpp_engine/cabi_span.hpp) *(Strided `CAbiSpan<T>` für pitched GPU-Speicher)*<br/>• [`cpp_engine/discrete_adjoint.hpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/SolverSIMPLEPISOGemini38FlashHigh/cpp_engine/discrete_adjoint.hpp) *(RAMP Brinkman-Modell $\kappa(\gamma)$)*<br/>• [`src/components/RhieChowFVMView.tsx`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/SolverSIMPLEPISOGemini38FlashHigh/src/components/RhieChowFVMView.tsx) *(Interaktiver Rhie-Chow Checkerboard-Visualizer)* | Saubere C++20-Header für `CAbiSpan<T>` mit Stride-Unterstützung und sehr anschauliche interaktive UI-Darstellung der Rhie-Chow-Schachbrett-Dämpfung (*Hinweis: für $\eta_{\text{round}}$ und Stöchiometrie die Formeln aus `ChatGPT6SolMax`/`KimiK31` nutzen!*). |

---

## 7c. Kategorie `LMArena/Frontend & CAD` — Native `wgpu`/`egui`-Cockpits, WGSL-Shader, `CFDFLD03` In-Situ Post-Processing & `.axcad`
Ordner: [`resources/reference_spickzettel/LMArena/Frontend/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend) & [`resources/reference_spickzettel/LMArena/CAD/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/CAD)

| Spickzettel / Modell | Bewertung | Wichtigste Bookmark-Dateien (Direkt-Links) | Wofür wir diesen Spickzettel nutzen |
| :--- | :---: | :--- | :--- |
| **[`ChatGPT6LunaMaxCAENoSync`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/ChatGPT6LunaMaxCAENoSync)** *(ChatGPT 6 Luna Max: „FLUX / CFD“)* | ⭐⭐⭐⭐⭐ **(5.0/5)** | • [`reference/rust/src/buffers.rs`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/ChatGPT6LunaMaxCAENoSync/reference/rust/src/buffers.rs) *(Zero-Copy `bytemuck` Parser für `CFDGEO01`, `CFDMSH02`, `CFDFLD03`)*<br/>• [`reference/rust/src/viewport.rs`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/ChatGPT6LunaMaxCAENoSync/reference/rust/src/viewport.rs) *(Camera-Relative `f64->(f32_hi, f32_lo)` Split, Reverse-Z & Async 1×1 `R32Uint` Pick)*<br/>• [`reference/rust/src/ipc.rs`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/ChatGPT6LunaMaxCAENoSync/reference/rust/src/ipc.rs), [`physics.rs`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/ChatGPT6LunaMaxCAENoSync/reference/rust/src/physics.rs) & [`mesh_quality.rs`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/ChatGPT6LunaMaxCAENoSync/reference/rust/src/mesh_quality.rs) *(Tokio NDJSON Bridge, `RevisionClock`, `AbsoluteP` vs `ReducedPRgh`, Flat Quality)*<br/>• [`reference/shaders/mesh_inspect.wgsl`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/ChatGPT6LunaMaxCAENoSync/reference/shaders/mesh_inspect.wgsl), [`field_unlit.wgsl`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/ChatGPT6LunaMaxCAENoSync/reference/shaders/field_unlit.wgsl), [`surface_lic.wgsl`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/ChatGPT6LunaMaxCAENoSync/reference/shaders/surface_lic.wgsl) & [`streamline.wgsl`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/ChatGPT6LunaMaxCAENoSync/reference/shaders/streamline.wgsl) | **Goldstandard für unser Rust `wgpu` + `egui` Cockpit (Option C):** Idiomatisches, getestetes Rust-Crate für Zero-Copy-Binärpuffer, Reverse-Z, 8-Tap Depth-EDL, `@compute`-Shader Surface-LIC, GPU-instanzierte Streamline-Ribbons und die lockfreie `RevisionClock`. |
| **[`CAEVisualisation1Unknown.txt`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/CAEVisualisation1Unknown.txt)** & **[`CAEVisualisation2Unknown.txt`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/CAEVisualisation2Unknown.txt)** *(Paket 3 `CFDFLD03` Deep-Dive)* | ⭐⭐⭐⭐⭐ **(4.9/5)** | • [`CAEVisualisation1Unknown.txt#L78-L280`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/CAEVisualisation1Unknown.txt#L78-L280) & [`#L462-L480`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/CAEVisualisation1Unknown.txt#L462-L480) *(64-Byte `CFDFLD03` Header, Hardware SSE4.2 `_mm_crc32_u64` & 21-Bit 3D-Hilbert-Index)*<br/>• [`CAEVisualisation2Unknown.txt#L279-L667`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/CAEVisualisation2Unknown.txt#L279-L667) *(Windows `CreateFileMappingA` & POSIX `shm_open` Lock-Free SPMC Triple-Buffer-Ring in C++20 & Rust)*<br/>• [`CAEVisualisation2Unknown.txt#L675-L963`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/CAEVisualisation2Unknown.txt#L675-L963) *(IEEE-754 XOR-Delta + LZ4/ZFP + Lag-Dropping WebSocket Streamer)*<br/>• [`CAEVisualisation2Unknown.txt#L1059-L1694`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/CAEVisualisation2Unknown.txt#L1059-L1694) *(Polyeder-Slicer, Cardano-$\lambda_2$ & $Q$-Kriterium, Face-Exit RK4/Cash-Karp Streamlines, 3-Ring WLSQ $\boldsymbol{\tau}_w$, Paket-4-Integrale)* | **Komplette C++20- & Rust-Implementierung für `Paket 3 (CFDFLD03)` & In-Situ Post-Processing:** Liefert alle 5 Post-Processing-Kerne, den plattformübergreifenden Shared-Memory-Ringbuffer und das komprimierte Remote-Streaming. |
| **[`Qwen27bCockpitCAENoSync`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/Qwen27bCockpitCAENoSync)** *(Qwen 27B: „HydroCore“)* | ⭐⭐⭐⭐½ **(4.6/5)** | • [`src/fields/colormaps.ts`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/Qwen27bCockpitCAENoSync/src/fields/colormaps.ts) *(Exakter $256\times 1$ Oklab-LUT-Generator mit Ansys-Band-Quantisierung)*<br/>• [`rust/src/render/shaders.wgsl`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/Qwen27bCockpitCAENoSync/rust/src/render/shaders.wgsl) & [`src/gl/shaders.ts`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/Qwen27bCockpitCAENoSync/src/gl/shaders.ts) *(2-Phasen MRT-Compositor, MatCap + 4-Tap Normal-EDL, Isolinien & LIC)*<br/>• [`src/gl/engine.ts`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/Qwen27bCockpitCAENoSync/src/gl/engine.ts) & [`src/units/parser.ts`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/Qwen27bCockpitCAENoSync/src/units/parser.ts) *(3D Slice-Plane-Gizmo, 4-Quadranten-Splitscreen & Unicode-SI-Parser)* | **Beste Vorlage für Oklab-LUT-Texturen, MRT-Compositing & 3D-Slice-Gizmo:** Kombiniert einen zweiphasigen MRT-Renderer (`[albedo, normal, id]`) mit wahrnehmungsgleichen Oklab-Farbtabellen und einem 4-Quadranten-Qualitäts-Splitscreen. |
| **[`Fable52xhighCockpit`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/Fable52xhighCockpit)** *(Fable 5.2 xHigh)* & **[`Qwen38maxCADRender1`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/Qwen38maxCADRender1)** *(Qwen 3.8 Max)* | ⭐⭐⭐⭐½ **(4.6/5)** | • [`Fable52xhighCockpit/src/components/BlockStack.tsx`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/Fable52xhighCockpit/src/components/BlockStack.tsx), [`Viewport3D.tsx`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/Fable52xhighCockpit/src/components/Viewport3D.tsx), [`colormaps.ts`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/Fable52xhighCockpit/src/lib/colormaps.ts) & [`units.ts`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/Fable52xhighCockpit/src/lib/units.ts)<br/>• [`Qwen38maxCADRender1/crates/cad_renderer/src/pipeline.rs`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/Qwen38maxCADRender1/crates/cad_renderer/src/pipeline.rs) & [`crates/cad_addons/src/rhai_engine.rs`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/Qwen38maxCADRender1/crates/cad_addons/src/rhai_engine.rs) | **Design-Referenz & Rhai-Addon-Architektur:** `Fable52xhighCockpit` definiert das Obsidian/Carbon-UI, den nTop-Block-Stack und die Colormaps; `Qwen38maxCADRender1` liefert ein komplettes 5-Crate Rust-Workspace (`wgpu 30` + `egui 0.37` + `rhai` Scripting-Addons). |
| **[`CADFiletypeGPT6Sol`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/CAD/CADFiletypeGPT6Sol)** *(GPT-6 Sol: „AXIOM `.axcad`“)* & **[`MuseEmberMax`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/MuseEmberMax)** | ⭐⭐⭐⭐☆ **(4.3/5)** | • [`AXIOM_FORMAT_SPEC.md`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/CAD/CADFiletypeGPT6Sol/public/AXIOM_FORMAT_SPEC.md) *(Trennung von Design-Intent & Binär-Cache, 6-Stufen-DAG-Invalidierung, PBR vs. Physik-Material)*<br/>• [`MuseEmberMax/src/App.tsx`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/MuseEmberMax/src/App.tsx) *(Interaktiver 64-Byte `CFDFLD03` Hex-Inspector & SPMC-Slot-Monitor)* | **Vorlage für Git-freundliche Projektdateien & `CFDFLD03`-Hex-Debugging:** Zeigt exakt, wie man deklarativen Intent (`manifest.json` / `project.toml`) von ableitbaren Binär-Caches trennt und Topologie-Konflikte bei B-Rep-Edits abfängt. |

---

## 7d. Vierte LMArena-Charge: Grenzschicht-Mesher, 3D-MMS/Adjoint-Verifikation, All-Mach/SPH-FVM, Cluster C & Cluster A (Neu vom 21.–22.11.2026)

| Ordner / Datei in `LMArena/` | Bewertung | Wichtigste C++20/CUDA-Dateien & Zeilen-Lesezeichen | Was wir konkret daraus übernehmen |
| :--- | :---: | :--- | :--- |
| **[`Mesher/BoundaryLayerMeshing1GPTAstra62max/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Mesher/BoundaryLayerMeshing1GPTAstra62max/octree_hexcore.cpp)** *(GPT Astra 6.2 Max)* | ⭐⭐⭐⭐⭐ **(9.9/10)** | • [`engine/superelements.hpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Mesher/BoundaryLayerMeshing1GPTAstra62max/engine/superelements.hpp) & [`engine/templates.hpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Mesher/BoundaryLayerMeshing1GPTAstra62max/engine/templates.hpp) *(23 kanonische Stromberg-Templates, 48 Symmetrien, 125-Bit Sub-Voxel-Voting)*<br/>• [`engine/geometry.hpp#L185-L204`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Mesher/BoundaryLayerMeshing1GPTAstra62max/engine/geometry.hpp#L185-L204) *(Quadratische Prismen-Jacobi-Schranke $\min_{t\in[0,1]}(At^2+Bt+C)$)*<br/>• [`engine/fa_mesh.hpp#L54-L70`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Mesher/BoundaryLayerMeshing1GPTAstra62max/engine/fa_mesh.hpp#L54-L70) *(Dreiecks-Abwicklungs-Geodäte & Dihedral-Krümmung)*<br/>• [`tests/certify_dyadic.py`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Mesher/BoundaryLayerMeshing1GPTAstra62max/tests/certify_dyadic.py) *(Exakte dyadische Rationalzahl-Zertifizierung)* | **Gold-Standard für Phase 2.5 Boundary-Layer, 23 Super-Elements & `faMesh` (`Snippet 25`):** Zertifiziert 0 Hanging Nodes, exakt 0 Gauss-Residuum und stetige Prismen-Positivität $\det\mathbf{J}(t) > 0$ für alle $t\in[0,1]$. |
| **[`Fable52high.txt`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Fable52high.txt)** *(Fable 5.2 High: `mphys` Rust + C++20)* | ⭐⭐⭐⭐⭐ **(9.8/10)** | • `quantity.hpp` *(Zeilen 9560–9845: 7-Exponenten-SI, `AbsolutePressurePa` vs. `GaugePressurePa` vs. `ReducedPressurePRgh`)*<br/>• `mesh_arena.hpp` *(Zeilen 9848–10060: 2-MiB-Page Bump-Arena + Epoch-Tagging)*<br/>• `deterministic.hpp` *(Zeilen 10063–10309: Skilling 3D-Hilbert, 4096-Blatt-Baumsumme, LSD-Radix)*<br/>• `selector.hpp` *(Zeilen 10312–11014: Zero-Alloc Bytecode-VM)* & `flight_recorder.hpp` *(Zeilen 11017–11318: `amips_tet`)* | **Bit-identischer Rust/C++20 Systems-Core (`Snippet 26`):** Garantiert threadzahl-unabhängige Reduktionen und 1:1 Parität zwischen Rust-Node-Manager und C++20-Kerneln. |
| **[`Solver/MultiphaseCompressible1PGT62SolMax/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/MultiphaseCompressible1PGT62SolMax/native/physics.hpp)** *(GPT 6.2 Sol Max)* | ⭐⭐⭐⭐⭐ **(9.7/10)** | • [`native/physics.hpp#L44-L93`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/MultiphaseCompressible1PGT62SolMax/native/physics.hpp#L44-L93) *(Geschlossene quadratische Peng-Robinson-EOS in $w=\sqrt{T}$)* & [`#L200-L265`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/MultiphaseCompressible1PGT62SolMax/native/physics.hpp#L200-L265) *(All-Mach HLLC & AUSM+-up)*<br/>• [`native/hybrid.hpp#L50-L92`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/MultiphaseCompressible1PGT62SolMax/native/hybrid.hpp#L50-L92) *(OPMIS Wendland-$C^2$ MLS-Transfer)*<br/>• [`native/film.hpp#L41-L186`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/MultiphaseCompressible1PGT62SolMax/native/film.hpp#L41-L186) *(2D-Wandfilm & Bai-Gosman 4-Regime-Splash)* | **Referenz für Cluster B (`Snippet 27`):** 51/51 bestandene C++20-Tests + CPU/CUDA-Parität (`< 5e-12`). Löst Peng-Robinson ohne Newton-Iteration und koppelt FVM, OPMIS-SPH und 2D-Wandfilm massenerhaltend ($4.08\times 10^{-15}$). |
| **[`Solver/MultiphysicsModules2GPT61SolMax/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/MultiphysicsModules2GPT61SolMax/public/solver/cluster_c.cpp)** *(GPT 6.1 Sol Max)* | ⭐⭐⭐⭐⭐ **(9.6/10)** | • [`public/solver/cluster_c.cpp#L195-L228`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/MultiphysicsModules2GPT61SolMax/public/solver/cluster_c.cpp#L195-L228) *(Nicht-orthogonale elliptische Flussprojektion `project_flux`)*<br/>• [`#L248-L346`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/MultiphysicsModules2GPT61SolMax/public/solver/cluster_c.cpp#L248-L346) *(2-RC-ECM + zukünftige Temperatur-Patankar-Bisektion & Farassat 1A)*<br/>• [`#L366-L410`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/MultiphysicsModules2GPT61SolMax/public/solver/cluster_c.cpp#L366-L410) *(Ni et al. 4-Schritt-MHD)* & [`#L510-L561`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/MultiphysicsModules2GPT61SolMax/public/solver/cluster_c.cpp#L510-L561) *(Exakte 3D Swept-Volume Simpson-BDF2-DGCL-Quadratur)* | **Referenz für Cluster C & 3D Polyeder-ALE (`Snippet 28`):** 35/35 bestandene Tests inkl. exakter Simpson-Swept-Volume-Quadratur ($1.21\times 10^{-17}\,\text{m}^3/\text{s}$ DGCL-Fehler auf verformten 3D-Zellen!). |
| **[`Mesher/FVMVerificationEngine1Inkling2Small/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Mesher/FVMVerificationEngine1Inkling2Small/engine/assembly.h)** *(Inkling 2 Small)* | ⭐⭐⭐⭐⭐ **(9.6/10)** | • [`engine/mesh.h#L430-L505`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Mesher/FVMVerificationEngine1Inkling2Small/engine/mesh.h#L430-L505) & [`engine/assembly.h#L206-L235`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Mesher/FVMVerificationEngine1Inkling2Small/engine/assembly.h#L206-L235) *(Implizite WLS-Gradienten-Einbettung $\mathbf{L}_{c,j}$ in $\mathbf{A}$)*<br/>• [`engine/assembly.h#L68-L108`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Mesher/FVMVerificationEngine1Inkling2Small/engine/assembly.h#L68-L108) *($2\times 2\times 2$ Gauss-Quellquadratur)* & [`#L330-L346`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Mesher/FVMVerificationEngine1Inkling2Small/engine/assembly.h#L330-L346) (`luSolveT`) | **Implizite Nicht-Orthogonalitäts-Matrix & IFT-Adjoint (`Snippet 26`):** Konvergiert bei $47.7^\circ$ Gitterverzerrung in **1 linearen Solve ohne Picard-Schleife** ($p_{\text{obs}} = 1.9586$) und trifft den Complex-Step-Adjoint auf $1.14\times 10^{-14}$. |
| **[`Mesher/FVMVerificationEngine2Gemini38Flashhigh/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Mesher/FVMVerificationEngine2Gemini38Flashhigh/cpp/fvm_solver.hpp)** *(Gemini 3.8 Flash High)* | ⭐⭐⭐⭐½ **(9.3/10)** | • [`cpp/geometry.hpp#L313-L424`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Mesher/FVMVerificationEngine2Gemini38Flashhigh/cpp/geometry.hpp#L313-L424) *(Tet-Pyramiden-Zellvolumen & Ebenen-Schnitt $\mathbf{m}_f^{\text{skew}}, \mathbf{k}_f^{\text{corr}}$)*<br/>• [`cpp/fvm_solver.hpp#L354-L396`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Mesher/FVMVerificationEngine2Gemini38Flashhigh/cpp/fvm_solver.hpp#L354-L396) *(Picard Deferred-Correction)* & [`cpp/adjoint.hpp#L220-L408`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Mesher/FVMVerificationEngine2Gemini38Flashhigh/cpp/adjoint.hpp#L220-L408) *(6-Param. IFT-Adjoint, $2.26\times 10^{-15}$ Fehler)* | **Sauberste modulare V&V-Suite:** Beweist den Ordnungsverlust von $p_{\text{obs}} = 1.951$ auf $0.964$ beim Abschalten von $\mathbf{k}_f^{\text{corr}}$ und prüft 6 geometrische Gitter-Pathologien. |
| **[`Solver/Turbulence3GPT6LunaMax/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Turbulence3GPT6LunaMax/cpp/include/cluster_a/cluster_a.hpp)** *(GPT-6 Luna Max)* | ⭐⭐⭐⭐½ **(9.2/10)** | • [`cpp/include/cluster_a/cluster_a.hpp#L483-L551`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Turbulence3GPT6LunaMax/cpp/include/cluster_a/cluster_a.hpp#L483-L551) *(Exakte Rang-1 Forchheimer-Jacobi-Matrix & P1-Marshak-Rand)*<br/>• [`cpp/cuda/cluster_a_kernels.cu#L52-L125`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Turbulence3GPT6LunaMax/cpp/cuda/cluster_a_kernels.cu#L52-L125) *(10 CUDA-Kerne: CSR-Gather & block-gekoppelte Patankar-SST)* | **Referenz für Cluster-A CUDA-Kerne & Forchheimer-Jacobi-Matrix (`Snippet 29`):** Einzige Implementierung mit exakter analytischer Tangentenmatrix $J_{ij} = \mu D_{ij} + \frac{1}{2}\rho(|\mathbf{u}|F_{ij} + \frac{(\mathbf{F}\mathbf{u})_i u_j}{|\mathbf{u}|})$. |
| **[`Solver/Turbulence1ClaudeHaiku55med/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Turbulence1ClaudeHaiku55med/cpp/include/mp_turbulence_cht.hpp)** & **[`Turbulence2ClaudeHaiku55med/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Turbulence2ClaudeHaiku55med/cpp/cluster_a.hpp)** | ⭐⭐⭐⭐½ **(9.0 & 8.8/10)** | • [`Turbulence1.../mp_turbulence_cht.hpp#L187-L241`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Turbulence1ClaudeHaiku55med/cpp/include/mp_turbulence_cht.hpp#L187-L241) *(Newton-Patankar SST & SA-noft2)*<br/>• [`Turbulence2.../cluster_a.hpp#L236-L275`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Turbulence2ClaudeHaiku55med/cpp/cluster_a.hpp#L236-L275) *(Jayatilleke-$P$ Thermowandgesetz)* & [`#L429-L462`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Turbulence2ClaudeHaiku55med/cpp/cluster_a.hpp#L429-L462) *(Aitken-$\Delta^2$ Robin-Robin CHT)* | **100 % Verifikationsrate (30/30 & 36/36 Checks, `Snippet 29`):** Aitken-$\Delta^2$ Robin-Robin CHT konvergiert in **3 Schritten** auf $8.79\times 10^{-11}\,\text{K}$ an die monolithische Lösung! |
| **[`Solver/MultiphysicsModules1GeminiArgon4High/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/MultiphysicsModules1GeminiArgon4High/cpp/cluster_c_multiphysics.cpp)** & **[`MultiphysicsModuleGLM53.txt`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/MultiphysicsModuleGLM53.txt)** | ⭐⭐⭐⭐½ **(9.0 & 8.6/10)** | • [`cluster_c_multiphysics.cpp#L419-L476`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/MultiphysicsModules1GeminiArgon4High/cpp/cluster_c_multiphysics.cpp#L419-L476) *(Hatchard-Spotnitz mit SEI-Tunneling $t_{\text{SEI}}$ & Rosenbrock-W)* & [`#L1107-L1146`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/MultiphysicsModules1GeminiArgon4High/cpp/cluster_c_multiphysics.cpp#L1107-L1146) *(PICA Blowing-Newton)*<br/>• [`MultiphysicsModuleGLM53.txt`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/MultiphysicsModuleGLM53.txt) *(Zeilen 1264–1565 & 3073–3295: $5\times 5$ `expm_phi1` & `Ros2`)* | **Elektrochemie- & PICA-Ablations-Perlen (`Snippet 28`):** Dynamische SEI-Schichtdicken-Barriere $\exp(-t_{\text{SEI}}/t_{\text{SEI},0})$, Transpirations-Blowing $\psi_{\text{blow}} = \phi/(e^\phi-1)$ und $5\times 5$ Matrix-Exponential-Integrator. |
| **[`Mesher/BoundaryLayerMeshing2MistralLarge4high/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Mesher/BoundaryLayerMeshing2MistralLarge4high/mesher/engine.h)** & **[`Solver/Turbulence2GLM53max/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Turbulence2GLM53max/src/cpp/cluster_a_radiation.hpp)** | ⭐⭐⭐⭐☆ **(8.6 & 8.5/10)** | • [`MistralLarge4high/mesher/engine.h#L145-L162`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Mesher/BoundaryLayerMeshing2MistralLarge4high/mesher/engine.h#L145-L162) *(Sichtkegel-Projektion $\cos 65^\circ$)* & [`quality.h#L51-L64`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Mesher/BoundaryLayerMeshing2MistralLarge4high/mesher/quality.h#L51-L64) *(Pyramiden-Faltungstest)*<br/>• [`Turbulence2GLM53max/.../cluster_a_wall.hpp#L89-L135`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Turbulence2GLM53max/src/cpp/cluster_a_wall.hpp#L89-L135) *(Spalding + Newton $u_\tau$)* & [`cluster_a_radiation.hpp#L161-L274`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Turbulence2GLM53max/src/cpp/cluster_a_radiation.hpp#L161-L274) *($S_8/S_{16}$ fvDOM)* | **Spalding-Newton-$u_\tau$, $S_8/S_{16}$ fvDOM & Pyramiden-Qualität (`Snippets 25 & 29`):** Liefert den 128/512-Richtungs-fvDOM-Sweep mit Spiegel-Reflexion und das exakte $\operatorname{tr}(\mathbf{g}^2)$-WALE. |
| **[`BoundaryLayerMeshing1Inkling2mini`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Mesher/BoundaryLayerMeshing1Inkling2mini/engine/geometry.hpp)** (6.2), **[`FVMVerificationEngine1Nemotron35SuperVL`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Mesher/FVMVerificationEngine1Nemotron35SuperVL/verification_engine.cpp)** / **[`FVMVerificationEngineAUnknown.txt`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/FVMVerificationEngineAUnknown.txt)** (5.5), **[`Turbulence1MM31flash`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Turbulence1MM31flash/)** (5.2) & **[`MultiphysicsModules1GLM53`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/MultiphysicsModules1GLM53/)** (0.0) | ⭐⭐☆☆☆ **(0.0–6.2/10)** | • `Inkling2mini/engine/geometry.hpp#L31-L45` *(Kompensierte `KahanVec3`-Summation — Rest wegen Fake-$J_{\text{ENS}}$ nicht nutzen)*<br/>• *Red-Team-Ausschluss:* `Nemotron35SuperVL` (nur 3/6 WLS-Nachbarn, Fake-FD-Adjoint), `Turbulence1MM31flash` (12/16 Tests rot, `NaN` in P1) und `MultiphysicsModules1GLM53` (leeres Vite-Template). | **Ausschließlich `KahanVec3` aus `Inkling2mini` nutzen; alle anderen durch die Top-10-Referenzen oben ersetzt!** |

---

## 7e. Fünfte LMArena-Charge: Phase-3B Thermische Strahlung (`P1`, Pixelated `fvDOM`, `WSGGM`, BVH-`S2S`) & Anisotropes Multi-Region `CHT` (Neu vom 02.12.2026)

| Ordner / Datei in `LMArena/Solver/` | Bewertung | Wichtigste C++20/CUDA-Dateien & Zeilen-Lesezeichen | Was wir konkret daraus übernehmen (inkl. Red-Team-Hinweisen) |
| :--- | :---: | :--- | :--- |
| **[`Solver/Radiation2Gemini4HydrogenHigh/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Radiation2Gemini4HydrogenHigh/include/radiation_fvdom.hpp)** *(Gemini 4 Hydrogen High)* | ⭐⭐⭐⭐⭐ **(9.4/10)** | • [`include/radiation_p1.hpp#L124-L283`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Radiation2Gemini4HydrogenHigh/include/radiation_p1.hpp#L124-L283) *(Überrelaxiertes P1 + konsistente Marshak-Robin-Elimination mit M-Matrix-Check + Newton-Patankar $+16 a n^2 \sigma T^3 V$)*<br/>• [`include/radiation_fvdom.hpp#L106-L234`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Radiation2Gemini4HydrogenHigh/include/radiation_fvdom.hpp#L106-L234) *(Echte Truelove/Fiveland Level-Symmetric $S_4/S_8$ & Gauss-Legendre $S_4/S_8$)*, [`#L386-L575`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Radiation2Gemini4HydrogenHigh/include/radiation_fvdom.hpp#L386-L575) *(Kahn Wavefront-DAG + Cycle-Breaker + Anderson `AA(6)`)* & [`#L585-L782`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Radiation2Gemini4HydrogenHigh/include/radiation_fvdom.hpp#L585-L782) *(GCL-exakte $12\times 12$ Overhang-Pixelation $D_{\text{out}}+D_{\text{in}}\equiv w_l(\boldsymbol{\Omega}_l\cdot\mathbf{n}_f)$ + Sinkhorn-Knopp 3D-Householder-Spiegelmatrix)*<br/>• [`include/radiation_wsggm_s2s.hpp#L63-L170`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Radiation2Gemini4HydrogenHigh/include/radiation_wsggm_s2s.hpp#L63-L170) *(Original Smith, Shen & Friedman 1982 WSGGM-Tabellen + 4-Band-Surrogat)* & [`#L565-L754`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Radiation2Gemini4HydrogenHigh/include/radiation_wsggm_s2s.hpp#L565-L754) *(AABB-BVH + exaktes Stokes-Doppelkontur-Kantenintegral + symmetrisches Sinkhorn-Knopp S2S)*<br/>• [`include/cht_multiregion.hpp#L289-L528`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Radiation2Gemini4HydrogenHigh/include/cht_multiregion.hpp#L289-L528) & [`#L660-L777`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Radiation2Gemini4HydrogenHigh/include/cht_multiregion.hpp#L660-L777) *(Konormale $3\times 3$-SPD-Zerlegung $\mathbf{S}_f^* = \mathbf{K}_f\mathbf{S}_f$, $R_{\text{contact}}$-Serienwiderstand & Küttler-Wall Aitken-$\Delta^2$)*<br/>• [`include/cuda_radiation_kernels.cuh#L61-L320`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Radiation2Gemini4HydrogenHigh/include/cuda_radiation_kernels.cuh#L61-L320) & [`tests/verify_phase3b.cpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Radiation2Gemini4HydrogenHigh/tests/verify_phase3b.cpp) | **Primäre Gold-Referenz für Phase 3B (`Snippets 34 & 35`):** Unter VS 2026 `cl /std:c++20 /O2 /D__restrict__=__restrict` live kompiliert und **4/4 Tests bestanden** ($S_8$-$E_2$ `0.278%`, gekrümmter 3D-Spiegel `5.73e-15`, S2S-Reziprozität `1.99e-17` & Closure `1.09e-14`, 30°-rotierter $3\times 3$-Tensor + $R_{\text{contact}}$ CHT `5.12e-13 K` in 5 Aitken-Schritten).<br/>*3 Mini-Fixes beim Portieren:* (1) In `cht_multiregion.hpp:540` `rad_diag_/rad_rhs_` auch im finalen Post-Sync addieren; (2) in `radiation_wsggm_s2s.hpp:217` `owner`-Zelle statt Index `0` für Wand-Molenbrüche nehmen und Stokes-Kontur nur bei unverbauter Sicht zwischen Nachbarflächen aktivieren; (3) in `radiation_fvdom.hpp:891` `eps * Ib_w` ohne `PI / C_half` wählen, falls strikte Isotherm-Invarianz Vorrang hat. |
| **[`Solver/Radiation2MetaEmberMuseSpark13/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Radiation2MetaEmberMuseSpark13/cpp/tests/verify_phase3b.cpp)** (4.5/10) & **[`Solver/Radiation1MuseEmberMax/index.html`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Radiation1MuseEmberMax/index.html)** (2.5/10) | ⭐⭐☆☆☆ **(2.5–4.5/10)** | • [`MetaEmber.../cpp/tests/verify_phase3b.cpp#L434-L462`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Radiation2MetaEmberMuseSpark13/cpp/tests/verify_phase3b.cpp#L434-L462) *(1D analytischer Péclet-Konvektions-Diffusions-Check)*<br/>• [`MuseEmberMax/index.html#L1393-L1416`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Radiation1MuseEmberMax/index.html#L1393-L1416) *(Kompakte $u=1/t$ Simpson-Integration für $E_2(\tau), E_3(\tau)$)* | **Red-Team-Ausschluss für die Solver-Kerne:** `MetaEmberMuseSpark13` fällt in Live-Tests 3 & 4 durch (Overhang-Vorzeichenfehler zerstört Diagonalpositivität, $\mathbf{S}_f$- statt $\mathbf{K}_f\mathbf{S}_f$-Zerlegung ignoriert $K_{xy}$-Kreuzdiffusion auf orthogonalen Gittern, `aitkenOmega` ist toter Code, erfundene WSGGM-Potenzgesetze). `MuseEmberMax` hat lineares `T` statt `T^4` in P1, `rho=0 -> NaN` in BiCGSTAB, $S_2$ statt $S_8$ und verwirft im BVH bis zu 50 % der Dreiecke. *(Nur die beiden verlinkten Test-Hilfsfunktionen sind nutzbar; `Radiation1Arbela.txt` ist ein leerer Abbruch.)* |

---

## 7f. Sechste LMArena-Charge: Phase-3C Akustik (`Helmholtz-PML`, `CSL-AMG`, `FWH`, `RANS-Noise`) & Phase-3D Spezies/Chemie (`ROS3P/MPRK22`, `TCI`, `Washcoat`) (Neu vom 04.12.2026)

| Ordner / Datei in `LMArena/Solver/` | Bewertung | Wichtigste C++20/CUDA-Dateien & Zeilen-Lesezeichen | Was wir konkret daraus übernehmen (inkl. Red-Team-Fixes) |
| :--- | :---: | :--- | :--- |
| **[`Solver/Species2TencentHy4/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Species2TencentHy4/public/native/include/mrf/stiff_chemistry.hpp)** *(Tencent Hy4: „MRF/CAT“)* | ⭐⭐⭐⭐☆ **(8.1/10)** | • [`public/native/include/mrf/stiff_chemistry.hpp#L258-L597`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Species2TencentHy4/public/native/include/mrf/stiff_chemistry.hpp#L258-L597) *(Const-$P$/$V$ variabel-$c_p$ Temperatur-Zeile, KPP `ROS3`/`RODAS3` & lineares M-Matrix Kopecz-Meister `MPRK22(alpha)` + `long double` Element-Projektion)*<br/>• [`public/native/src/chemistry.cu#L38-L391`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Species2TencentHy4/public/native/src/chemistry.cu#L38-L391) *(`__ballot_sync` + `__match_any_sync` CUDA-Steifheits-Binning & `ros3pBinnedKernel`)*<br/>• [`public/native/include/mrf/wall_catalysis.hpp#L53-L66`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Species2TencentHy4/public/native/include/mrf/wall_catalysis.hpp#L53-L66) & [`#L214-L270`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Species2TencentHy4/public/native/include/mrf/wall_catalysis.hpp#L214-L270) *(Langmuir-Hinshelwood-Inhibition & 2D achsensymm. Graetz-Kanal-FV)*<br/>• [`public/native/tools/aot_mechanism.py`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Species2TencentHy4/public/native/tools/aot_mechanism.py) *(`H2/Air` + `CH4/O2` GRI-3.0 NASA-7)* | **Co-Gold-Referenz 1 für Phase 3D (`Snippets 37 & 38`):** Live unter VS 2026 kompiliert und **100 % bestanden** (`rc=0`, Jacobian vs. Complex-Step `1.09e-15`, Elementdrift `3.47e-18`, Flammen-$T$ `1.0e-14`).<br/>*Portierungs-Fixes:* (1) In `species_transport.hpp:245` Vorzeichen in `diffuse` umdrehen (`-=/+=`); (2) in `afcAdvect:286` Kuzmin-Bounds pro Spezies $s$ berechnen und danach $\alpha_e = \min_s \alpha_e^{(s)}$ synchronisieren; (3) Soret mit $Y_k(1-Y_k)$ gewichten; (4) in `mprk22Step:554` Zwischen-$T_2$ aus Enthalpie lösen. |
| **[`Solver/Species1MuseWonderMax/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Species1MuseWonderMax/public/code/stiff_chemistry.hpp)** *(Muse Wonder Max: „ReactFlow-20“)* | ⭐⭐⭐⭐☆ **(7.7/10)** | • [`public/code/stiff_chemistry.hpp#L95-L358`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Species1MuseWonderMax/public/code/stiff_chemistry.hpp#L95-L358) *(100 % geschlossene analytische Ableitungen für Arrhenius, Van't Hoff $K_c$, 3rd-Body, **Troe** inkl. $\partial F/\partial T$ & **SRI**!)* & [`#L392-L431`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Species1MuseWonderMax/public/code/stiff_chemistry.hpp#L392-L431) *(Lang-Verwer `ROS3P` & Rang `ROS34PW2`)*<br/>• [`public/code/tci_edc_pasr.hpp#L41-L161`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Species1MuseWonderMax/public/code/tci_edc_pasr.hpp#L41-L161) *(Echter Magnussen Fine-Structure PSR-ODE-Reaktor `EDC` + `PaSR` + glatter $Re_t$-Übergang)*<br/>• [`public/code/species_transport.hpp#L172-L302`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Species1MuseWonderMax/public/code/species_transport.hpp#L172-L302) *(Neufeld $\Omega^{(1,1)*},\Omega^{(2,2)*}$, Wilke-$\mu$, Hirschfelder-Curtiss $D_{k,m}$, $V_c$ & $\sum h_k J_k$)*<br/>• [`public/code/wall_catalysis.hpp#L41-L195`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Species1MuseWonderMax/public/code/wall_catalysis.hpp#L41-L195) *(Speziesweise Bosanquet + Platte/Kugel-Thiele $\eta_k$ + analytischer Newton-Robin-Löser)* | **Co-Gold-Referenz 2 für Phase 3D (`Snippets 37 & 38`):** Ergänzt `TencentHy4` exakt um die analytische Troe/SRI-Jacobi-Matrix (`< 1e-12` gegen Complex-Step ohne CS-Shortcut), volle Neufeld/Wilke-Transportkoeffizienten und den echten Fine-Structure-PSR-`EDC`-Löser!<br/>*Portierungs-Fixes:* (1) Nichtlineares `MPRK22` hier ignorieren (`TencentHy4`s lineares `MPRK22` nutzen!); (2) in `wall_catalysis.hpp:167` auf der Gasseite Bulk-`Dm[k]/dn` statt Pore-`Deff[k]/dn` nehmen; (3) `W`-LU in `ROS` einmal pro Schritt faktorisieren; (4) `Y_k(1-Y_k)` an Soret multiplizieren. |
| **[`Solver/Helmholtz2Knight/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Helmholtz2Knight/cpp/helmholtz_csl_precond.hpp)** (5.8/10) & **[`Solver/Helmholtz2Seed21ProPreview/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Helmholtz2Seed21ProPreview/src/code/helmholtz_csl_precond.hpp.ts)** (3.8/10) | ⭐⭐⭐☆☆ **(5.8 & 3.8/10)** | • [`Helmholtz2Knight/cpp/acoustics_helmholtz_pml.hpp#L180-L223`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Helmholtz2Knight/cpp/acoustics_helmholtz_pml.hpp#L180-L223) *(Sutherland-Hodgman + Newell PLIC-Flächenschnitt & harmonisches $a_f$)*<br/>• [`Helmholtz2Knight/cpp/helmholtz_csl_precond.hpp#L178-L302`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Helmholtz2Knight/cpp/helmholtz_csl_precond.hpp#L178-L302) *(Sparse IKJ `ilu0_factor` & `isai0_factor`)*<br/>• [`Helmholtz2Knight/cpp/acoustics_fwh.hpp#L82-L159`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Helmholtz2Knight/cpp/acoustics_fwh.hpp#L82-L159), [`#L208-L227`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Helmholtz2Knight/cpp/acoustics_fwh.hpp#L208-L227) & [`#L377-L459`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Helmholtz2Knight/cpp/acoustics_fwh.hpp#L377-L459) *(Polygon-Quadratur, Newton-$\tau_{\text{ret}}$, Cooley-Tukey FFT Welch-PSD & Terzbänder)*<br/>• [`Seed21ProPreview/src/code/acoustics_helmholtz_pml.hpp.ts#L216-L237`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Helmholtz2Seed21ProPreview/src/code/acoustics_helmholtz_pml.hpp.ts#L216-L237) & [`helmholtz_csl_precond.hpp.ts#L92-L164`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Helmholtz2Seed21ProPreview/src/code/helmholtz_csl_precond.hpp.ts#L92-L164), [`#L309-L387`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Helmholtz2Seed21ProPreview/src/code/helmholtz_csl_precond.hpp.ts#L309-L387) *(2-Double `BSR2System` `[A,B;-B,A]`, CUDA `bsr2_spmv_kernel` & BSR2-Galerkin $\mathbf{P}^T\mathbf{A}\mathbf{P}$)* + [`acoustics_rans_sources.hpp.ts#L97-L127`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Helmholtz2Seed21ProPreview/src/code/acoustics_rans_sources.hpp.ts#L97-L127) (`compute_proudman`) | **Baustein-Referenzen für Phase 3C Akustik (`Snippet 36`, NICHT ungeprüft 1:1 kopieren!):** Beide haben Assemblierungs-/Vorzeichenbugs (`Knight`: 11/23 Live-Fails weil `blk_.B == 0` in `flush()` und `-coefR` auf `nb`-Diagonale fehlt; `Seed21`: Screened-Poisson-Vorzeichen & `ow == nb`).<br/>**Kein Re-Run nötig:** Kombination dieser verlinkten Bausteine + unser bereits verifiziertes permeables/bewegtes **Farassat-1A** aus [`MultiphysicsModules2GPT61SolMax/.../cluster_c.cpp#L295-L342`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/MultiphysicsModules2GPT61SolMax/public/solver/cluster_c.cpp#L295-L342) + die **3 exakten Formeln in `Snippet 36`** ($1/\rho$-symmetrisiertes PML, $e^{-i\omega t}$-konsistenter `CSL`-Shift $(1+i\beta_{\text{csl}})k_\alpha^2$ & exaktes Gor'kov $f_2$) deckt Phase 3C zu 100 % ab! |
| **[`Solver/Species2Knight/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Species2Knight/cpp/include/pyrocat/cuda/stiff_warps.cuh)** (5.8/10), **[`Species1Qwen3827b/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Species1Qwen3827b/)** (2.2/10) & **[`Helmholtz1Mimov26Pro/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Helmholtz1Mimov26Pro/index.html)** (1.5/10) | ⭐☆☆☆☆ **(1.5–5.8/10)** | • [`Species2Knight/.../cuda/stiff_warps.cuh#L303-L361`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Species2Knight/cpp/include/pyrocat/cuda/stiff_warps.cuh#L303-L361) *(Lockstep bin-uniformes Substep-Warp-Layout — einziges Cherry-Pick)* | **Red-Team-Ausschluss:** `Species2Knight` hat `(a-1)` statt `(1-a)` in Troe, kaputtes `aot_generator.py` (`NameError`) und Fake-Heun-`MPRK22`. `Species1Qwen3827b` kompiliert nicht und hat kaputte NASA-7-Polynome ($a_5 T^3$ statt $a_5/T$). `Helmholtz1Mimov26Pro` kompiliert nicht und faket Tests auf einem 0-Zellen-Gitter (`72.4 == 72.4`). |

---

## 7g. Siebte LMArena-Charge: Phase-3E Mehrphasen (`THINC/QQ`-VOF, `Balanced-Force CSF + p_rgh`, Kavitation & `O(1)` `CellFaceCSR`-DPM + 2D `EWF`) (Neu vom 07.12.2026)

| Ordner / Datei in `LMArena/Solver/` | Bewertung | Wichtigste C++20/CUDA-Dateien & Zeilen-Lesezeichen | Was wir konkret daraus übernehmen (inkl. Live-VS-2026-Tests & Red-Team-Fixes) |
| :--- | :---: | :--- | :--- |
| **[`Solver/VOF1Gemini4CarbonHigh/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/VOF1Gemini4CarbonHigh/multiphase_thinc_vof.hpp)** *(Gemini 4 Carbon High)* | ⭐⭐⭐⭐⭐ **(9.3/10)** | • [`polyhedral_mesh.hpp#L180-L214`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/VOF1Gemini4CarbonHigh/polyhedral_mesh.hpp#L180-L214) *(Analytisches $C^1$-`exactTetPositiveVolume` ohne 3D-Clipping)* & [`#L281-L450`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/VOF1Gemini4CarbonHigh/polyhedral_mesh.hpp#L281-L450) *(Exakte Polyeder-Geometrie, `CellFaceCSR` & 4-Pt-Tet-Quadratur)*<br/>• [`multiphase_thinc_vof.hpp#L18-L73`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/VOF1Gemini4CarbonHigh/multiphase_thinc_vof.hpp#L18-L73) *(Überlauffreies `logCoshDiffStable` & Swept-Prism-`THINC/QQ`)* & [`#L158-L315`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/VOF1Gemini4CarbonHigh/multiphase_thinc_vof.hpp#L158-L315) *(WLS-Quadratik-Fläche, 2-Step-Newton & Face-Aperture $\alpha_f$)*<br/>• [`balanced_csf.hpp#L158-L419`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/VOF1Gemini4CarbonHigh/balanced_csf.hpp#L158-L419) *(2-Pass gekoppelte RDF + 7-Term-Quartic-Paraboloid-Krümmung `{1,x,y,x²,xy,y²,r⁴}`)* & [`#L641-L722`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/VOF1Gemini4CarbonHigh/balanced_csf.hpp#L641-L722) *(Balanced-Force `CSF` + `p_rgh`)*<br/>• [`cavitation_phase_change.hpp#L65-L174`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/VOF1Gemini4CarbonHigh/cavitation_phase_change.hpp#L65-L174) *(Alle 4 Modelle `SchnerrSauer`/`Kunz`/`ZGB`/`Lee` mit `dmDot/dp <= 0`)*<br/>• [`dpm_wallfilm_coupled.hpp#L92-L360`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/VOF1Gemini4CarbonHigh/dpm_wallfilm_coupled.hpp#L92-L360) & [`#L425-L715`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/VOF1Gemini4CarbonHigh/dpm_wallfilm_coupled.hpp#L425-L715) *(Bai-Gosman, 2D-`faMesh`-EWF & `O(1)` Sub-Triangle baryzentrisches `CellFaceCSR`-Tracking)*<br/>• [`multiphase_cuda_kernels.cuh#L24-L553`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/VOF1Gemini4CarbonHigh/multiphase_cuda_kernels.cuh#L24-L553) *(Alle 5 Dual-Target `MP_HD` CUDA-Kerne inkl. `sm_60+` `double` `atomicAdd`)* | **Co-Gold-Referenz 1 für Phase 3E (`Snippets 39 & 40`) — absoluter Volltreffer:** 206 KB reines C++20/CUDA, unter VS 2026 (`cl /std:c++20 /O2 /openmp`) fehlerfrei kompiliert und **16/16 Live-Checks PASSED in 5.89 s** (`rc=0`): 3D-LeVeque auf verzerrten Polyedern `0.000e+00` Massendrift (`L1=1.74e-3`, `1.79` Zellen), exaktes-$\kappa$ `|u|_para=5.69e-17 m/s`, **echte numerische 3D-Krümmung `0.478%` (inviscid) / `0.452%` (viscous)** bei $\rho_l/\rho_g=1000$, Ranz-Marshall $d^2$-Gesetz `2.39e-15`, 115 `O(1)`-CSR-Hops (0 KD-Tree) & 4-Phasen-Massenbilanz `0.000e+00`.<br/>*Portierungs-Fixes:* (1) In `multiphase_thinc_vof.hpp:458-507` wiederholen die 3 MULES-Pässe identisches Single-Pass-Zalesak-FCT $\to$ echtes iteratives Restfluss-MULES aus `VOF2Gemini4Neon` (`L2005-L2040`) einsetzen; (2) für gekoppelte Venturi-Kavitation das `assemble`/`finalize`-Schema aus `VOF2Fable52Max` nutzen (nicht `deltaM = rho_l * V * (aOld - aNew)` mit unkompensiertem `vMix`!). |
| **[`Solver/VOF2Fable52Max/index.html`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/VOF2Fable52Max/index.html)** *(Fable 5.2 Max: „PolyMP“)* | ⭐⭐⭐⭐⭐ **(9.1/10)** | • [`index.html#L403-L747`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/VOF2Fable52Max/index.html#L403-L747) *(`multiphase_thinc_vof.hpp`: 3D-`THINC/QQ` auf agglomerierten 10-Face-Polyedern, `conservativeBoundRepair` & atomikfreie Gather-CUDA-Kerne `L716-L745`)*<br/>• [`index.html#L748-L1044`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/VOF2Fable52Max/index.html#L748-L1044) *(`balanced_csf.hpp`: Face-Flux-Projektion mit echten Inlet/Outlet-Rändern)*<br/>• [`index.html#L1045-L1198`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/VOF2Fable52Max/index.html#L1045-L1198) *(`cavitation_phase_change.hpp`: C++20-Concept `MassTransferModel` & exakt massenkonservierendes `PhaseChangeSource::assemble/finalize`!)*<br/>• [`index.html#L1199-L1483`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/VOF2Fable52Max/index.html#L1199-L1483) *(`dpm_wallfilm_coupled.hpp`: Gefalteter-Kanten-Impulstransport `ut = uu - mUp*along - mDn*along` `L1326` & volle 2-Wege-DPM-Dilatation)* | **Co-Gold-Referenz 2 für Phase 3E (`Snippet 40`):** Live unter VS 2026 **16/17 PASSED in 6.7 s** auf **30.003 echten agglomerierten Polyedern** (schärfste Bandbreite **`1.30` Zellen**, `0.000e+00` Massendrift, `5.76e-16` 4-Phasen-Massenfehler inkl. offenem Venturi-Inlet/Outlet **ohne** Bernoulli-Shortcut!). Einziger Mini-Fail: 6-Term-Paraboloid-Krümmung liegt bei `1.937 %` statt `< 1.5 %` (`Ca = 1.66e-3`).<br/>*Portierungs-Hinweis:* Für `rhoF` in `balanced_csf.hpp:945` arithmetische/Face-Aperture-Mittelung statt `harmonicMix` prüfen (für $\mu_f$ & $1/\rho_f$ ist harmonisch korrekt), und für Krümmung `CarbonHigh`s 7-Term-Quartic nutzen. |
| **[`Solver/VOF2Gemini4Neon/index.html`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/VOF2Gemini4Neon/index.html)** *(Gemini 4 Neon: „PolyPhase::VOF“)* | ⭐⭐⭐⭐☆ **(8.7/10)** | • [`index.html#L1532-L2198`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/VOF2Gemini4Neon/index.html#L1532-L2198) *(`multiphase_thinc_vof.hpp`: Gauss-Jacobi(0,2) Pyramiden-Quadratur `L1688-L1786` & **echtes iteratives Multi-Pass-MULES** `L2005-L2040`!)*<br/>• [`index.html#L2198-L2814`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/VOF2Gemini4Neon/index.html#L2198-L2814) *(`balanced_csf.hpp`: 3D $3\times 3\times 7$ Height-Function + Scheufler-Roenby RDF Fallback)*<br/>• [`index.html#L2815-L3199`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/VOF2Gemini4Neon/index.html#L2815-L3199) *(`cavitation_phase_change.hpp`: $C^1$-`dm_dot/dp` FD-verifiziert auf `4.4e-12..3.6e-8` inkl. nichtlinearem Clausius-Clapeyron `LeeThermal`!)*<br/>• [`index.html#L4247-L4294`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/VOF2Gemini4Neon/index.html#L4247-L4294) *(Härtester 1000:1-geschichteter Hydrostatik-Test auf verzerrten 12-Face-Polyedern: `1.86e-16 m/s`!)* | **Starke Cherry-Pick-Ergänzung (`Snippets 39 & 40`):** Live unter VS 2026 **17/19 PASSED in 0.50 s** auf verzerrten 12-Face-Polyedern (`1.46`–`1.59` Zellen VOF-Breite, `6.0e-16` Massendrift, `2.20e-15` 4-Phasen-Bilanz).<br/>*Portierungs-Fixes:* (1) Test 2C verfehlt `< 1.5 %` knapp (`1.599 %`) und 1-Pass-Jacobi-Viskosität dämpft 2C-Vortex nicht (`1.98e-2 -> 1.99e-2`); (2) CUDA-Kerne (`L2159, L2799`) nutzen `atomicAdd` statt `CellFaceCSR`-Gather (für unseren 4-Quadranten-Vertrag #4 auf Gather umstellen). |
| **[`Solver/VOF1GPT6AstraMax/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/VOF1GPT6AstraMax/public/cpp/multiphase_thinc_vof.hpp)** *(GPT-6 Astra Max: „PolyFlow“)* | ⭐⭐⭐☆☆ **(5.8/10)** | • [`public/cpp/multiphase_thinc_vof.hpp#L14-L55`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/VOF1GPT6AstraMax/public/cpp/multiphase_thinc_vof.hpp#L14-L55) *(Safeguarded Newton+Bisektion auf `6.66e-16`)*<br/>• [`public/cpp/balanced_csf.hpp#L12-L16`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/VOF1GPT6AstraMax/public/cpp/balanced_csf.hpp#L12-L16) (`corrected_normal_gradient`) & [`multiphase_kernels.cu#L22-L28`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/VOF1GPT6AstraMax/public/cpp/multiphase_kernels.cu#L22-L28) *(Atomikfreies `csr_flux_update_kernel`)* | **Kompakte, ehrliche Unit-Operator-Referenz (49 KB + ASan/UBSan-Report):** Kompiliert & besteht alle eigenen Unit-Checks (`rc=0`), deklariert aber ehrlich: *„Not a production solver or full 3D CFD benchmark suite“* (nur 1D-THINC, kein Poisson-Löser, 3-Würfel-Mini-Mesh; in `cavitation_phase_change.hpp:65` zudem `dt` statt `V_i` im `pressure_diagonal`-Term). Nur für die 3 verlinkten Mini-Helfer heranziehen. |

---

## 7h. Achte LMArena-Charge: Phase-3F 3D Solid-FVM, Partitionierte (`IQN-ILS`) & Monolithische Euler'sche FSI, RBF-ALE/DGCL & Rotor-Stator AMI/HB (Neu vom 08.12.2026)

| Ordner / Datei in `LMArena/Solver/` | Bewertung | Wichtigste C++20/CUDA-Dateien & Zeilen-Lesezeichen | Was wir konkret daraus übernehmen (inkl. Live-VS-2026-Tests & Red-Team-Fixes) |
| :--- | :---: | :--- | :--- |
| **[`Solver/PHFVMFSI2Gemini4NeonHigh/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/PHFVMFSI2Gemini4NeonHigh/solid_fvm.hpp)** *(Gemini 4 Neon High)* | ⭐⭐⭐⭐⭐ **(9.5/10)** | • [`solid_fvm.hpp#L44-L86`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/PHFVMFSI2Gemini4NeonHigh/solid_fvm.hpp#L44-L86) & [`#L514-L824`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/PHFVMFSI2Gemini4NeonHigh/solid_fvm.hpp#L514-L824) *(3D CC-Solid-FVM Thermo-Elastizität + Total-Lagrangian Neo-Hookean/SVK PK1, Demirdžić-Cardiff Householder-Symmetrie, Rhie-Chow-Solid & Distance-2-Colored Newton-Krylov)*<br/>• [`fsi_partitioned_ale.hpp#L77-L273`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/PHFVMFSI2Gemini4NeonHigh/fsi_partitioned_ale.hpp#L77-L273) *(Twice-MGS Thin-QR `IQN-ILS` mit `q_reuse` + Kuttler-Wall Aitken-$\Delta^2$)*, [`#L283-L381`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/PHFVMFSI2Gemini4NeonHigh/fsi_partitioned_ale.hpp#L283-L381) *(Dual-konservativer Wendland-C2-RBF-Transfer $\mathbf{F}_s=\mathbf{H}^T\mathbf{F}_f$)* & [`#L387-L593`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/PHFVMFSI2Gemini4NeonHigh/fsi_partitioned_ale.hpp#L387-L593) *($1/(d_{\text{wall}}^2+\varepsilon^2)$ Harmonic-ALE + exakte Simpson-BDF2-DGCL)*<br/>• [`fsi_monolithic_eulerian.hpp#L29-L79`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/PHFVMFSI2Gemini4NeonHigh/fsi_monolithic_eulerian.hpp#L29-L79) & [`#L139-L212`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/PHFVMFSI2Gemini4NeonHigh/fsi_monolithic_eulerian.hpp#L139-L212) *(Exakte Fattal-Kupferman SPD Log-Conformation $\boldsymbol{\Psi}=\ln\mathbf{B}$ inkl. degenerierter Eigenwerte + exakter Fluid-Reset $\mathbf{B}=\mathbf{I}$)*<br/>• [`turbomachinery_hb_ami.hpp#L49-L168`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/PHFVMFSI2Gemini4NeonHigh/turbomachinery_hb_ami.hpp#L49-L168) & [`#L210-L434`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/PHFVMFSI2Gemini4NeonHigh/turbomachinery_hb_ami.hpp#L210-L434) *($4\times 4$-Rodrigues $\mathbf{T}_{NB}$, schiefsymmetrische Source-Separated HB-Matrix $\mathbf{E}$ & Sutherland-Hodgman $2\pi$-Periodik-AMI)*<br/>• [`fsi_cuda_kernels.cuh#L29-L248`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/PHFVMFSI2Gemini4NeonHigh/fsi_cuda_kernels.cuh#L29-L248) *(Alle 4 `FSI_HD` CUDA-Kerne 100 % atomikfreies `CellFaceCSR`-Gather!)* | **Alleinige Gold-Referenz für Phase 3F (`Snippets 41 & 42`) — 100 % Komplett-Treffer:** 207 KB reines C++20/CUDA, unter VS 2026 (`cl /std:c++20 /O2 /openmp`) in `2.18 s` kompiliert und **27/27 quantitative Gates PASSED in 0.54 s** (`rc=0`): Verzerrter 3D-Lamé-Zylinder (`1.32%` Radial / `0.22%` Hoop / `0.15%` Thermo-$\sigma_{zz}$ / Householder `4.38e-16`), Neo-Hookean 30 % Stretch+Shear quadratischer Newton (`1.959`, PK1 `1.06e-14`, `min det F = 1.1003`), Added-Mass $\rho_f/\rho_s=2.0$ (`IQN-ILS` `4.50` vs. Aitken `44.0` Iter/Step = **`9.78×` schneller**, Kraft/Arbeit `1.24e-16`/`4.24e-16`), Simpson-BDF2-DGCL **`7.66e-17 m³/s`** & Free-Stream `2.13e-14 m/s`, Euler'sche FSI `min λ(B)=0.8677`, Fluid-Reset `0.00e+00`, Scherwelle `0.279%`, AMI `|∑w-1|=9.99e-15` / Impuls `1.12e-15`, HB-Womersley `5.98e-05` / Energie `1.08e-19`.<br/>*Portierungs-Hinweise:* (1) Für Struktur-Dynamik **`TimeIntegrator::NEWMARK_BETA`** (`L310, L455-463`) bzw. Generalized-$\alpha$ nutzen — der optionale `BDF2`-Zweig (`L316, L467`) verwendet `(u - 2*u_old + u_old2)/dt^2` statt 2.-Ordnungs-Rückwärts-BDF2 auf $(\mathbf{u},\mathbf{v})$; (2) bei extremer Hyperelastizität ($>100\%$ Dehnung) im Neumann-Rand-Fixpunkt (`L559`) den konsistenten Tangentenmodul statt linearem `K_P` einsetzen. |
| **[`Solver/PHFVMFSI3Seed21ProPreview/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/PHFVMFSI3Seed21ProPreview/cpp/verify_fsi_solid.cpp)** (4.5/10), **[`PHFVM1DSv41FlashMax/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/PHFVM1DSv41FlashMax/index.html)** (2.5/10), **[`PHFVMFSI3Qwen35FlashNext/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/PHFVMFSI3Qwen35FlashNext/)**, **[`PHFVMFSIQwen38Max.txt`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/PHFVMFSIQwen38Max.txt)** & **[`PHFVMFSI1Haiku55Medium/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/PHFVMFSI1Haiku55Medium/index.html)** (0–2/10) | ⭐☆☆☆☆ **(0–4.5/10)** | *Keine Übernahme* | **Red-Team-Ausschluss:** `Seed21ProPreview` scheitert live in 3 harten Gates (`rc=1`: `IQN-ILS` == `Aitken` mit 37 Iter, `min λ(B)=0.0` verliert SPD, DGCL `3.38e-4`, Free-Stream `1.14e-2`). `DSv41FlashMax` & `Haiku55Medium` liefern nur HTML-UI-Excerpts ohne kompilierbares C++20; `Qwen35FlashNext` (nur 2 Header) und `Qwen38Max.txt` (abgebrochenes Debug-Transkript) sind unvollständig. |

---

## 7i. Neunte LMArena-Charge: Phase-4 Diskreter IFT-Adjoint, Direkte STEP-NURBS-Formoptimierung, Thermo-Fluid SIMP/MMA & FOSM-Robustheit (Neu vom 08.12.2026 + MDO-Archiv vom 23.11.2026)

| Ordner / Datei in `LMArena/Optimization/` | Bewertung | Wichtigste C++20/CUDA-Dateien & Zeilen-Lesezeichen | Was wir konkret daraus übernehmen (inkl. Live-VS-2026-Tests & Red-Team-Fixes) |
| :--- | :---: | :--- | :--- |
| **[`Optimization/ShapeOptimization2Fable52Max/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Optimization/ShapeOptimization2Fable52Max/cpp/discrete_adjoint_ift.hpp)** *(Fable 5.2 Max)* | ⭐⭐⭐⭐⭐ **(9.8/10)** | • [`cpp/discrete_adjoint_ift.hpp#L208-L345`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Optimization/ShapeOptimization2Fable52Max/cpp/discrete_adjoint_ift.hpp#L208-L345) *(Einheitlicher `SpAD<T>`-gekoppelter `(u,p,T)`-Kern inkl. Rhie-Chow $\partial D_f/\partial\gamma$)*, [`#L421-L467`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Optimization/ShapeOptimization2Fable52Max/cpp/discrete_adjoint_ift.hpp#L421-L467) *(Komplex-gestörter Tangent-on-Adjoint-IFT-Löser)* & [`#L470-L508`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Optimization/ShapeOptimization2Fable52Max/cpp/discrete_adjoint_ift.hpp#L470-L508) *(Exaktes Binomial-Revolve Checkpointing)*<br/>• [`cpp/simp_mma_topopt.hpp#L17-L133`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Optimization/ShapeOptimization2Fable52Max/cpp/simp_mma_topopt.hpp#L17-L133) *(Überlauffreies KS/LSE, Wang-Guest-Heaviside, SPD-Helmholtz-Filter + Adjoint)*, [`#L136-L303`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Optimization/ShapeOptimization2Fable52Max/cpp/simp_mma_topopt.hpp#L136-L303) *(Vollständiges Svanberg-2002 Primal-Dual Interior-Point `MMA`)* & [`#L309-L386`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Optimization/ShapeOptimization2Fable52Max/cpp/simp_mma_topopt.hpp#L309-L386) *(Strong-Wolfe L-BFGS)*<br/>• [`cpp/nurbs_shape_adjoint.hpp#L38-L166`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Optimization/ShapeOptimization2Fable52Max/cpp/nurbs_shape_adjoint.hpp#L38-L166) *(Rationale NURBS + Twice-MGS `ContinuityProjector` + matrixfreies Cholesky-`RbfMorph` & Reverse)* & [`#L237-L312`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Optimization/ShapeOptimization2Fable52Max/cpp/nurbs_shape_adjoint.hpp#L237-L312) *(Farin $C^0/G^1/C^2$-Projektor, $\partial L/\partial(\mathbf{P},w)$ & $C^1$-Wanddicken-Guards)*<br/>• [`cpp/fosm_robust_opt.hpp#L38-L85`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Optimization/ShapeOptimization2Fable52Max/cpp/fosm_robust_opt.hpp#L38-L85) *(87-Zeilen Juwel: exakter FOSM-Mixed-HVP $\nabla_\theta\Phi$ per Forward-over-Reverse Complex-Step in **1** Adj.-Solve!)*<br/>• [`cpp/adjoint_cuda_kernels.cuh#L1-L114`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Optimization/ShapeOptimization2Fable52Max/cpp/adjoint_cuda_kernels.cuh#L1-L114) *(Alle 4 atomikfreien Gather-CUDA-Kerne)* | **Co-Gold-Referenz 1 für Phase 4 (`Snippets 43 & 44`) — höchste Verifikationsstrenge im Repo:** 125 KB super-sauberes C++20/CUDA, unter VS 2026 in `2.89 s` kompiliert und **31/31 quantitative Gates PASSED in 42.04 s** (`rc=0`): 125 verzerrte Polyeder (>6 Faces, `48.2°` Non-Orth., Closure `4.27e-17`), `dL/dgamma_i` vs. CS (`h=1e-30`) **`2.83e-15`** (`frozen-D` failt sichtbar bei `9.33%`!), Taylor `2.0000`, volle `NURBS(P,w)->RBF->Geom->Flow`-Kette **`3.00e-14`** (Taylor `2.0002`); SIMP-MMA mit **2 gleichzeitig aktiven Constraints** (`g_vol=-7.12e-8`, `g_Tmax=-5.30e-8`, `-61.0%` Flow-Power, binär **`M_nd=1.13%`**), Revolve (48 Steps / 5 Snaps) **`0.00e+00`**; 2-Patch-NURBS (158 Polyeder, 40 CPs) `dp -26.5%`, **Farin $G^1$ `6.11e-16` & $C^2$ `1.55e-15`**, 0 invertierte Zellen; FOSM ($\kappa=3$, korr. $\boldsymbol{\Sigma}$) $\nabla_\theta\Phi$ vs. CS **`2.49e-13`**, $3\sigma$ `41.135 -> 40.294` + unabhängiger Worst-Case-Re-Solve bestätigt `42.584 < 43.882`!<br/>*Skalierungs-Hinweis:* Für Millionen-Zellen-Netze die `SpAD`-Vollmatrix durch das matrixfreie Reverse-Mode-Gather aus `HydrogenHigh` (oder LLVM Enzyme auf demselben Kern) ersetzen. |
| **[`Optimization/ShapeOptimization1Gemini4HydrogenHigh/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Optimization/ShapeOptimization1Gemini4HydrogenHigh/discrete_adjoint_ift.hpp)** *(Gemini 4 Hydrogen High)* | ⭐⭐⭐⭐⭐ **(9.6/10)** | • [`discrete_adjoint_ift.hpp#L721-L870`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Optimization/ShapeOptimization1Gemini4HydrogenHigh/discrete_adjoint_ift.hpp#L721-L870) & [`#L1050-L1125`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Optimization/ShapeOptimization1Gemini4HydrogenHigh/discrete_adjoint_ift.hpp#L1050-L1125) *(Hand-abgeleitetes **matrixfreies Reverse-Mode-Adjoint** mit atomikfreiem `FaceBarOut`-Gather inkl. exaktem Rhie-Chow $\partial D_f/\partial\gamma$!)*<br/>• [`discrete_adjoint_ift.hpp#L1234-L1650`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Optimization/ShapeOptimization1Gemini4HydrogenHigh/discrete_adjoint_ift.hpp#L1234-L1650) *(Distance-2 `Dual<Scalar>` 5×5-Block-Jacobi, 5×5-Block-ILU(0) & holomorphes Restarted-GMRES)*<br/>• [`simp_mma_topopt.hpp#L205-L515`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Optimization/ShapeOptimization1Gemini4HydrogenHigh/simp_mma_topopt.hpp#L205-L515) *(Svanberg-2002 Primal-Dual Schur-Komplement MMA)*<br/>• [`nurbs_shape_adjoint.hpp#L1-L400`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Optimization/ShapeOptimization1Gemini4HydrogenHigh/nurbs_shape_adjoint.hpp#L1-L400), [`fosm_robust_opt.hpp#L1-L176`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Optimization/ShapeOptimization1Gemini4HydrogenHigh/fosm_robust_opt.hpp#L1-L176) & [`adjoint_cuda_kernels.cuh#L1-L293`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Optimization/ShapeOptimization1Gemini4HydrogenHigh/adjoint_cuda_kernels.cuh#L1-L293) | **Co-Gold-Referenz 2 für Phase 4 (`Snippets 43 & 44`) — Produktions-Speicherarchitektur für Großnetze:** 251 KB reines C++20/CUDA, unter VS 2026 in `3.58 s` kompiliert und **100 % ALL GATES PASSED in 19.97 s** (`rc=0`): `<Jv,ψ> == <v,J^T ψ>` **`1.50e-15`**, `dL/dgamma_i` vs. CS **`1.98e-15`** (`frozen-D` failt bei `4.02%`), volle `NURBS(P,w)->RBF->Geom->Flow`-Kette **`2.13e-15`** (Taylor `2.0038`), SIMP-MMA `-83.54%` Zielfunktion (`g1_vol=-1.15e-7`), Revolve `0.00e+00`, NURBS-L-BFGS `dp -47.17%` ($G^1$ **`2.22e-16`**), FOSM $\nabla_\theta\Phi$ vs. CS **`7.64e-13`**, alle 4 CUDA-Kerne Parität `0.00e+00`. **Perfekte Ergänzung zu `Fable52Max`:** liefert den handgeschriebenen matrixfreien Reverse-Mode-`FaceBarOut`-Gather-Pfad und 5×5-Block-ILU(0)-GMRES ohne Sparse-AD-Memory-Overhead! |
| **[`Optimization/Optimization1Hy4/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Optimization/Optimization1Hy4/)** (7.2/10) & **[`Optimization2Nemotron35Supervl/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Optimization/Optimization2Nemotron35Supervl/)** (6.0/10) *(Archiv 23.11.2026)* | ⭐⭐⭐☆☆ **(6.0–7.2/10)** | • [`Optimization1Hy4/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Optimization/Optimization1Hy4/) *(Läuft live `rc=0` in `0.57 s`: Chain-CS `4.44e-15`, FOSM vs. 10k MC `0.28%`, Revolve 48/4)* | **Überholt durch das Co-Gold-Paar `Fable52Max` + `HydrogenHigh`:** Beide älteren Nov-23-MDO-Suiten kompilieren und laufen zwar sauber (`rc=0`), decken aber nur vereinfachte 2D/Skalar-Systeme ab. Nur noch als optionaler FOSM-vs.-10k-Monte-Carlo-Vergleichs-Referenzwert relevant. |
| **[`Optimization/ShapeOptimization1Seed21ProPreview/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Optimization/ShapeOptimization1Seed21ProPreview/)**, **[`ShapeOptimization2Seed21ProPreview/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Optimization/ShapeOptimization2Seed21ProPreview/)**, **[`Optimization1DSv41FlashMax/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Optimization/Optimization1DSv41FlashMax/)** & **[`Optimization2Qwen3827b/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Optimization/Optimization2Qwen3827b/)** | ⭐☆☆☆☆ **(1.0–4.0/10)** | *Keine Übernahme* | **Red-Team-Ausschluss:** `ShapeOpt1Seed21Pro` kompiliert nicht (`mdot_sg` undeclared / Syntaxfehler `verify_phase4_adjoint_opt.cpp:105`); `ShapeOpt2Seed21Pro` ist reine React-UI ohne C++20; `Optimization1DSv41FlashMax` crasht live (`rc=3221226505`, `dsigma/dgamma` `31.3%` & Shape-Grad `111.8%` Fehler!); `Optimization2Qwen3827b` crasht mit Access Violation (`rc=3221225477`) in MMA. |

---

## 7j. Zehnte LMArena-Charge: Phase-5A Elektromagnetik, FreeMHD-DtN, All-Mach IMEX-MHD (`mhd_plasma`), Koopman-TDFN Batterie & Grüner H₂-Elektrolyseur (Neu vom 12.12.2026)

| Ordner / Datei in `LMArena/Solver/` | Bewertung | Wichtigste C++20/CUDA-Dateien & Zeilen-Lesezeichen | Was wir konkret daraus übernehmen (inkl. Live-VS-2026-Tests & Red-Team-Audit) |
| :--- | :---: | :--- | :--- |
| **[`Solver/MHDPlasmaElectrochemical2Gemini4NeonHigh/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/MHDPlasmaElectrochemical2Gemini4NeonHigh/mhd_imex_fvm.hpp)** *(Gemini 4 Neon High)* | ⭐⭐⭐⭐⭐ **(9.6/10)** | • [`polyhedral_mesh.hpp#L263-L632`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/MHDPlasmaElectrochemical2Gemini4NeonHigh/polyhedral_mesh.hpp#L263-L632), [`#L727-L924`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/MHDPlasmaElectrochemical2Gemini4NeonHigh/polyhedral_mesh.hpp#L727-L924) & [`#L1069-L1259`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/MHDPlasmaElectrochemical2Gemini4NeonHigh/polyhedral_mesh.hpp#L1069-L1259) *(8-Face-Hexagonalprismen-Duct, 7-Block-Cubed-Sphere, `CellFaceCSR`, WLS & STL-ILU(0)-PCG/BiCGSTAB)*<br/>• [`mhd_imex_fvm.hpp#L55-L166`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/MHDPlasmaElectrochemical2Gemini4NeonHigh/mhd_imex_fvm.hpp#L55-L166) & [`#L280-L648`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/MHDPlasmaElectrochemical2Gemini4NeonHigh/mhd_imex_fvm.hpp#L280-L648) *(2-Pass Hodge `div(B)=0`, Low-$R_m$ `A-phi` & 3D verzerrter Hartmann-MHD)*<br/>• [`mhd_imex_fvm.hpp#L871-L1240`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/MHDPlasmaElectrochemical2Gemini4NeonHigh/mhd_imex_fvm.hpp#L871-L1240) *(FreeMHD sphärisches DtN via SPD-Woodbury-Cholesky + AGM-Biot-Savart)* & [`#L1246-L1694`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/MHDPlasmaElectrochemical2Gemini4NeonHigh/mhd_imex_fvm.hpp#L1246-L1694) *(4 Realgas-EOS + SPD Crank-Nicolson All-Alfvén/All-Mach IMEX-MHD)*<br/>• [`battery_koopman_tdfn.hpp#L45-L234`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/MHDPlasmaElectrochemical2Gemini4NeonHigh/battery_koopman_tdfn.hpp#L45-L234), [`#L420-L1002`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/MHDPlasmaElectrochemical2Gemini4NeonHigh/battery_koopman_tdfn.hpp#L420-L1002) & [`#L1012-L1282`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/MHDPlasmaElectrochemical2Gemini4NeonHigh/battery_koopman_tdfn.hpp#L1012-L1282) *(Koopman-ROM `M=12` + Zero-Alloc 400-CV SDIRK2 + P2D-TDFN + exakter 6×6-Jacobi-ROS2 Hatchard-Spotnitz)*<br/>• [`electrolyzer_pemfc.hpp#L38-L374`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/MHDPlasmaElectrochemical2Gemini4NeonHigh/electrolyzer_pemfc.hpp#L38-L374) *(32-CV nichtlineare Leverett-J-FVM + PEMWE/PEMFC + Blasenblockade $A_{\text{EC}}$)* & [`em_electrochem_cuda.cuh#L59-L818`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/MHDPlasmaElectrochemical2Gemini4NeonHigh/em_electrochem_cuda.cuh#L59-L818) *(4 strikt NVCC-saubere Gather-Only-CUDA-Kerne, 0 `atomicAdd`, 0 `std::` in `EM_HD`)* | **Unangefochtene Allein-Gold-Referenz für Phase 5A (`Snippets 45 & 46`):** 281 KB reines C++20/CUDA, unter VS 2026 in `4.63 s` kompiliert und **37/37 Gates PASSED in 0.80 s** (`rc=0`): 1.728 verzerrte 8-Face-Polyeder (`52.9°` Non-Orth., Hartmann `0.20–0.48%`, Hodge `1.56e-14`), **9.504-Zellen Cubed-Sphere FreeMHD-DtN** (`0.625% A` / `0.958% B`, **`108.4× / 60.0×` besser als Dirichlet**), 640-Zellen 3D-IMEX-MHD (`0.626%` Alfvén @ `Ma=1e-3`, `dt/dt_ac = 81.3×`, Noble-Abel + VdW, `div B = 3.68e-14`), gekoppeltes P2D-TDFN (`0.68 / 1.54 mV`, **`490.4×` Solid-Diffusions-Speedup** vs. Zero-Alloc 400-CV SDIRK2!), organisch-invarianter ROS2-Runaway (`8.72e-15` Energiebilanz ohne Clamping!), PEMWE+PEMFC (`0.00e+00` Faraday, `26.66%` Blasen-Ablation), alle 4 CUDA-Kerne `<= 2.5e-14` vs. echte CPU-Löser.<br/>*Portierungs-Hinweise:* (1) In `solve_electric_potential_phi` (`L292-313`) für allgemeine leitende Wände noch `T_vec`-Korrektur analog `solve_vector_potential_A` ergänzen; (2) für Überschall `Ma > 1` advektiven Druckterm in `rhs_p` (`L1601-1611`) ergänzen; (3) `std::function` in OpenMP-Schleife (`polyhedral_mesh.hpp:564`) per `noexcept`-Funktor kapseln (`AGENTS.md` Regel 5). |
| **[`Solver/MHDPlasmaElectrochemical1Gemini4ArgonHigh/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/MHDPlasmaElectrochemical1Gemini4ArgonHigh/battery_koopman_tdfn.hpp)** (5.2/10), **[`MHDPlasmaElectrochemical1NitenniPuro/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/MHDPlasmaElectrochemical1NitenniPuro/)** (4.6/10) & **[`MHDPlasmaElectrochemical2TencentHy4/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/MHDPlasmaElectrochemical2TencentHy4/)** (2.4/10) | ⭐⭐☆☆☆ **(2.4–5.2/10)** | • *(Nur 1 Mathe-Notiz)* [`ArgonHigh/battery_koopman_tdfn.hpp#L98-L139`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/MHDPlasmaElectrochemical1Gemini4ArgonHigh/battery_koopman_tdfn.hpp#L98-L139) *(2-Moment Padé-12.-Modus)* | **Red-Team-Ausschluss:** `ArgonHigh` besteht zwar 29/29, enthält aber **2 fatale Cheats in Test 1b** (DtN verwirft FVM in `r >= R_coil` und setzt exakte Dipolformel ein `L874-890`; IMEX-MHD friert `rho, u.x, p, e_int` ein und rechnet 1D-Lax-Wendroff-FD `L989-1037`), 32k Heap-Allocs im FVM-Benchmark, 44 `std::`-Calls in `EM_HD` & selbstvergleichende CUDA-Parität. `NitenniPuro` scheitert in 4 Live-Gates (`div B ~3e-11`, 4C `2.21 mV`, `7.6×` Subnormal-Stall) + 1D-Shortcuts. `TencentHy4` nutzt 100 % analytische Fourier-/Legendre-Shortcuts + `hex_volume == 0` (`L106-120`) & kaputtes `pmm *= ... * pmm`. |

---

## 7k. Elfte LMArena-Charge: Phase-5C LPBF Schmelzen/Erstarren + Fresnel-Raytracing, Entropy-Compatible High-Wi Viskoelastizität & 4-Wege GPU `CFD-DEM` / `QMOM` (Neu vom 12.12.2026)

| Ordner / Datei in `LMArena/Solver/` | Bewertung | Wichtigste C++20/CUDA-Dateien & Zeilen-Lesezeichen | Was wir konkret daraus übernehmen (inkl. Live-VS-2026-Tests & Red-Team-Audit) |
| :--- | :---: | :--- | :--- |
| **[`Solver/MeltingSolidificationNonNewtonianSolver2GPTAstra63Max/index.html`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/MeltingSolidificationNonNewtonianSolver2GPTAstra63Max/index.html)** *(GPT Astra 6.3 Max: „PhaseForge“)* | ⭐⭐⭐⭐⭐ **(9.5/10)** | • [`index.html#L439-L797`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/MeltingSolidificationNonNewtonianSolver2GPTAstra63Max/index.html#L439-L797) *(`polyhedral_mesh.hpp`: 3D-Polyeder, WLS, Sub-Tet-Quadratur & Nullmoden-freies Pressure-CG)*<br/>• [`index.html#L812-L1228`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/MeltingSolidificationNonNewtonianSolver2GPTAstra63Max/index.html#L812-L1228) *(`lpbf_melting_solidification.hpp`: Exaktes Enthalpie-Plateau, 3D-PLIC/THINC, komplexes Multi-Bounce-Fresnel-Raytracing, Balanced-Force CSF, Marangoni & Clausius-Clapeyron Recoil)*<br/>• [`index.html#L1243-L1625`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/MeltingSolidificationNonNewtonianSolver2GPTAstra63Max/index.html#L1243-L1625) *(`viscoelastic_entropy_fvm.hpp`: Bernoulli-Fréchet `z/(e^z-1)`, konvexitätsgesichertes `advanceLog`, echte `arXiv:2606.04005` Entropie-Budget-Rekonstruktion & variationelles Adjoint-DEVSS-G)*<br/>• [`index.html#L1654-L2027`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/MeltingSolidificationNonNewtonianSolver2GPTAstra63Max/index.html#L1654-L2027) *(`cfd_dem_qmom.hpp`: 32-Band-MDR Cattaneo-Mindlin-Deresiewicz, 21-Bit-Morton-Hash, exakte Perrin/Jeffery-Sphäroide + `arXiv:2611.41624`-Platelets, Poinsot-Präzession & 4-Wege-`fourWayStep`)*<br/>• [`index.html#L2030-L2274`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/MeltingSolidificationNonNewtonianSolver2GPTAstra63Max/index.html#L2030-L2274) *(`Adaptive Wheeler QMOM`, Lognormal-`EQMOM` & Todesraten-CFL-realisierbares PBE)* & [`#L2294-L2433`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/MeltingSolidificationNonNewtonianSolver2GPTAstra63Max/index.html#L2294-L2433) *(`mfg_dem_cuda.cuh`: 4 NVCC-saubere Gather-Only-CUDA-Kerne + `DeviceArray<T>` RAII-Launcher!)* | **Unangefochtene Allein-Gold-Referenz für Phase 5C (`Snippet 47`):** Alle 6 C++20/CUDA-Dateien sauber in `<script type="text/plain" data-file="...">`-Tags eingebettet; extrahiert unter VS 2026 in `2.65 s` kompiliert und **58/59 Gates PASSED in 0.31 s** (einziger Mini-Fail: `1.897e-13 < 1.000e-13` reine unkompensierte FP64-Rundungsdrift über 30.000 Stefan-Schritte — mit Kahan-Summe exakt `0.000e+00`!). Stefan `1.1e-4`, Birikh `8.6e-5`, PLIC + Multi-Bounce-Fresnel `0.00e+00` (`1.63×` Gain), Oldroyd-B `2.1e-16` / Giesekus `3.3e-8`, **Wi=25 `0.00e+00` Entropie-Exzess** (Ablation: Direkt-`B` verliert SPD bei Schritt 1, `λ_min = -249.1`!), 336-Partikel Morton-Hash == All-Pairs (`0` Abweichungen, Impuls `0.00e+00`), 4-Wege-Impuls `8.2e-17`, QMOM bimodal `1.16e-15` + EQMOM `2.58e-14` + `2048/2048` 100 % Hankel-Realisierbarkeit, alle 4 `MD_HD`-CUDA-Kerne `<= 2.9e-15` (0 `atomicAdd`, 0 `std::`!).<br/>*Portierungs-Hinweise:* (1) `fluidizedBed` prüft statische Model-A-Kraftbilanz statt dynamischer Bettwirbelung (für dynamische 3D-Fluidized-Bed-Integration siehe `HydrogenHigh/cfd_dem_qmom.hpp#L502-L722`); (2) in `heatFace` (`L1107`) `f.nonorth` auch für viskose Diffusion ergänzen; (3) für große LPBF-Netze `traceRays` (`L1011`) mit BVH beschleunigen und `History` auf aktive Kontakte komprimieren. |
| **[`Solver/MeltingSolidificationNonNewtonianSolver1Gemini4HydrogenHigh/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/MeltingSolidificationNonNewtonianSolver1Gemini4HydrogenHigh/cfd_dem_qmom.hpp)** *(Gemini 4 Hydrogen High — Silver)* | ⭐⭐⭐☆☆ **(6.6/10)** | • *(Nur Sekundär-Referenz)* [`cfd_dem_qmom.hpp#L502-L722`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/MeltingSolidificationNonNewtonianSolver1Gemini4HydrogenHigh/cfd_dem_qmom.hpp#L502-L722) *(Dynamisches 3D-4-Wege-Wirbelschicht-Ergun-PDE)* | **Kein Co-Gold:** Kompiliert sauber, läuft aber unter VS 2026 ins **`> 120 s` Timeout** (keine Endlosschleife, sondern serialer BiCGSTAB/PCG-Bloat mit `rz < 1e-26`-Bug + ungeflushtes `stdout`). Außerdem kein echtes Entropy-Compatible Log-Conformation (explizites Euler + `[-35,35]`-Clamping), Fake-EQMOM-Stub, ungetestetes Central-Diff-VOF & `std::` in `MD_HD`. |
| **[`Solver/MeltingSolidificationNonNewtonianSolver2Fable51Max.txt`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/MeltingSolidificationNonNewtonianSolver2Fable51Max.txt)** (3.5/10) & **[`MeltingSolidificationNonNewtonianSolver1QeverixCoder20261211/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/MeltingSolidificationNonNewtonianSolver1QeverixCoder20261211/)** (2.8/10) | ⭐☆☆☆☆ **(2.8–3.5/10)** | *Keine Übernahme* | **Red-Team-Ausschluss:** `Fable51Max.txt` bricht nach 3/6 Headern ab. `QeverixCoder` kompiliert weder unter MSVC (`constexpr sqrt`) noch `nvcc` (undeklarierte `py`/`pz`) und enthält katastrophale Physikbugs (Fake-Log-Conformation rechnet explizites `B` + `1e-10`-Clipping + doppelt gezähltes `+ rate`, dimensionell falsches `saffman_lift`, Anti-Dämpfung im Tangentialkontakt, falsches Giesekus `tau_yy=0`, WLS ignoriert `owner`, `integrate_cell` Faktor 6× falsch, tautologischer Stefan/Ergun/Enthalpie-Test). |

---

## 7l. Zwölfte LMArena-Charge: Phase-5D Icing (`faMesh`), All-Knudsen `V-DUGKS` + TPS-Ablation (`ablation`), Porös-LTNE/Biot (`porous_hex`) & Monolithische Vibroakustik (Neu vom 12.12.2026)

| Ordner / Datei in `LMArena/Solver/` | Bewertung | Wichtigste C++20/CUDA-Dateien & Zeilen-Lesezeichen | Was wir konkret daraus übernehmen (inkl. Live-VS-2026-Tests & Red-Team-Audit) |
| :--- | :---: | :--- | :--- |
| **[`Solver/IcingAndAblation1Gemini4CarbonHigh/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/IcingAndAblation1Gemini4CarbonHigh/vdugks_ablation.hpp)** *(Gemini 4 Carbon High)* | ⭐⭐⭐⭐⭐ **(9.5/10)** | • [`polyhedral_mesh.hpp#L236-L577`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/IcingAndAblation1Gemini4CarbonHigh/polyhedral_mesh.hpp#L236-L577) & [`#L830-L1141`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/IcingAndAblation1Gemini4CarbonHigh/polyhedral_mesh.hpp#L830-L1141) *(3D-Polyeder, `CellFaceCSR`, WLS, 2D-`faMesh`-Extraktion, konservative Normalenverschiebung & konformer `InterfaceMapper`)*<br/>• [`icing_accretion.hpp#L70-L578`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/IcingAndAblation1Gemini4CarbonHigh/icing_accretion.hpp#L70-L578) *(4-Regime Messinger/Myers Dry/Rime/Glaze/RunningWet, Langmuir-Blodgett & atomikfreies Gather-Runback-CSR)*<br/>• [`vdugks_ablation.hpp#L37-L1171`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/IcingAndAblation1Gemini4CarbonHigh/vdugks_ablation.hpp#L37-L1171) *(Half-Range Power-Clustered DVS, 4×4-Gram-projizierter Shakhov, AP-DUGKS & Sparse-`cell_to_dvs` `Kn_GLL`-Switcher)* & [`#L1176-L1531`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/IcingAndAblation1Gemini4CarbonHigh/vdugks_ablation.hpp#L1176-L1531) *(160-Zellen Charring-Pyrolyse + Mickley-Blowing + nichtlineare SEB)*<br/>• [`porous_biot_vibroacoustics.hpp#L244-L806`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/IcingAndAblation1Gemini4CarbonHigh/porous_biot_vibroacoustics.hpp#L244-L806) *(Anisotropes Darcy-Forchheimer, Dual-Cell-HEX, hyperbolisches LTNE & 3D monolithische `4*nc`-Biot-Poroelastizität)* & [`#L812-L1099`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/IcingAndAblation1Gemini4CarbonHigh/porous_biot_vibroacoustics.hpp#L812-L1099) *(Monolithische komplexe `Solid-FVM <-> Helmholtz-PML` Vibroakustik + 2.-Ord.-eliminierte FSI-Kopplung `#L995-L1026`)*<br/>• [`special_physics_cuda.cuh#L90-L755`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/IcingAndAblation1Gemini4CarbonHigh/special_physics_cuda.cuh#L90-L755) *(Alle 4 `SP_HD` CUDA-Kerne strikt atomikfreies Gather!)* | **Unangefochtene Allein-Gold-Referenz für Phase 5D (`Snippet 48`):** 279 KB reines C++20/CUDA, unter VS 2026 in `5.18 s` kompiliert und **42/42 Gates PASSED in 6.50 s** (`rc=0`): Rime (-20 °C) & Glaze (-3 °C) Icing (`2.2–3.5e-16` Masse, `1.1e-16` Enthalpie), **echter All-Knudsen AP-DUGKS** gegen unabhängige Cercignani-Daneri/Willis-Fredholm-Integralgleichung (`Q(1.0)=1.5417` vs. `1.5425` = **`0.056 %`**, echtes Knudsen-Minimum, **`50.6×` RAM-Ersparnis**), Charring-Pyrolyse & Ablation (`s_dot` `8.50e-5`, Masse `2.36e-15`, SEB `4.68e-16`), LTNE (`0.058%`) + 3D `512`-DOF Terzaghi-Biot (`0.67% p` / `0.29% u`), monolithische Vibroakustik (`0.081%` PML-Transmission, Leistung `7.11e-15`, **Added-Mass-Resonanzverschiebung `993.46 -> 623.19` vs. exakt `623.18 rad/s` = `0.0012 %`**!), alle 4 CUDA-Kerne `<= 3.7e-16`.<br/>*Portierungs-Hinweise:* (1) `std::vector`-Allocs in `#pragma omp parallel` (`vdugks_ablation.hpp:684,734,837`) in vorallokierte Thread-Puffer auslagern (`AGENTS.md` Regel 5); (2) bei 3D-Biegeplatten & 3D-PML-Ecken `t_cross` und `s_y, s_z` in `VibroacousticSolver` ergänzen; (3) im rein unentwässerten Biot-Limes (`M_B -> inf, dt -> 0`) Brezzi-Pitkäranta/Rhie-Chow-Druckstabilisierung ergänzen; (4) für hybride DUGKS-Kontinuums-Interfaces exakte kinetische Face-Flüsse koppeln. |
| **[`Solver/IcingAndAblation1MuseEmberMax/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/IcingAndAblation1MuseEmberMax/polyhedral_mesh.hpp)** (5.2/10), **[`IcingAndAblation2Qwen38Max.txt`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/IcingAndAblation2Qwen38Max.txt)** (3.5/10) & **[`IcingAndAblationDSV41FlashHigh/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/IcingAndAblationDSV41FlashHigh/src/cpp/)** (2.0/10) | ⭐☆☆☆☆ **(2.0–5.2/10)** | • *(Nur optionaler Helfer)* [`MuseEmberMax/polyhedral_mesh.hpp#L514-L619`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/IcingAndAblation1MuseEmberMax/polyhedral_mesh.hpp#L514-L619) *(Non-konformer Sutherland-Hodgman `RegionMapper`)* | **Red-Team-Ausschluss:** `MuseEmberMax` scheitert in 4 Live-DUGKS-Gates (`45/49`, nicht-AP expliziter Halbschritt + 12-Pt Full-Range GH, OOB `vel_[-1]` in Runback, kein PML). `Qwen38Max.txt` bricht vor `verify_*.cpp` ab (fehlendes `exp(xi²)` in GH). **`DSV41FlashHigh` (59/59 in 7.3 ms) ist komplett entlarvt:** gefaketes V-DUGKS (`1 + 4*Kn^0.9`-Fit gegen eigene ODE-Formel!), gefakete Pyrolyse (`exp(-depth)*exp(-t)`), lineares Trivial-MMS für LTNE, kaputtes `PolyhedralMesh::box`-CSR (alle Faces in Zelle 0!), falsches Helmholtz-Vorzeichen (`-p'' + k²p = 0`), skalare `wetOmega()`-Formel statt Solver & `f(x)==f(x)` CUDA-Parität! |


---

## 8. Gold-Snippets & Direkt-Lesezeichen (Wichtigste Codeblöcke mit Zeilennummern)

Hier sind die wichtigsten „Gold-Blöcke“ aus deinen geklonten Repos direkt mit exakter Zeilennummer (`#L...`) und dem extrahierten Kern-Snippet dokumentiert:

---

### Snippet 1: Fused Single-Pass Gauss-Gradient (aus [`OpenFOAM_base/.../fusedGaussGrad.C#L86-L109`](file:///G:/Datein/Projects/CFDSolver/OpenFOAM_base/openfoam/src/fused/finiteVolume/fusedGaussGrad.C#L86-L109))
* **Warum wichtig:** Berechnet den Zellgradienten $\nabla \phi_i = \frac{1}{V_i} \sum_f \phi_f \mathbf{S}_f$ in einer einzigen Schleife über alle internen Flächen (`owner` / `neighbour`), ohne ein temporäres Oberflächenfeld im RAM anzulegen.
```cpp
// Aus fusedGaussGrad.C (Zeilen 86–109):
forAll(owner, facei)
{
    const GradType Sfssf = Sf[facei]*issf[facei];
    igGrad[owner[facei]]     += Sfssf;
    igGrad[neighbour[facei]] -= Sfssf;
}
// Rand-Patches aufaddieren und durch Zellvolumen teilen:
igGrad /= mesh.V();
```

---

### Snippet 2: Nullte-Ordnung-Randkonsistenz für Eulerian SPH-FVM (aus [`SPHinXsys/.../eulerian_ghost_boundary.cpp#L25-L41`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/CFD_Multiphysics/SPHinXsys/src/shared/particle_dynamics/general_dynamics/boundary_condition/eulerian_ghost_boundary.cpp#L25-L41))
* **Warum wichtig:** Exakte Umsetzung von **Gleichung (23)** aus deinem TU-München-Paper ([`MeshingFVM_SPH_2312.03542v1.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/MeshingFVM_SPH_2312.03542v1.pdf)): Berechnet für Randpartikel mit fehlenden Nachbarn den exakten FVM-Abschlussvektor $\mathbf{A}_{iS}^{ESPH} = -\sum_j V_j \nabla W_{ij}$.
```cpp
// Aus eulerian_ghost_boundary.cpp (Zeilen 29–41):
Vecd gradient_summation = Vecd::Zero();
Neighborhood &inner_neighborhood = inner_configuration_[index_i];
for (size_t n = 0; n != inner_neighborhood.current_size_; ++n)
{
    size_t index_j = inner_neighborhood.j_[n];
    Real dW_ijV_j = inner_neighborhood.dW_ij_[n] * Vol_[index_j];
    gradient_summation += dW_ijV_j * inner_neighborhood.e_ij_[n];
}
Real ghost_particle_dW_ijV_j = -gradient_summation.norm();
Vecd ghost_particle_eij      = -gradient_summation / ghost_particle_dW_ijV_j;
Real distance_to_ghost       = fabs(sph_body_->getInitialShape().findSignedDistance(pos_[index_i]));
```

---

### Snippet 3: HLLC Riemann-Löser mit Dissipations-Limiter (aus [`SPHinXsys/.../eulerian_riemann_solver.cpp#L95-L165`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/CFD_Multiphysics/SPHinXsys/src/shared/particle_dynamics/fluid_dynamics/eulerian_fluid_dynamics/eulerian_riemann_solver.cpp#L95-L165) & [`SU2/.../hllc.cpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/CFD_Multiphysics/SU2/SU2_CFD/src/numerics/flow/convection/hllc.cpp))
* **Warum wichtig:** Löst das eindimensionale Riemann-Problem an jeder Zell-/Partikelgrenze für kompressible Strömungen, Stoßwellen und Kavitationsblasen (Gleichung 7–16 im TUM-Paper).
```cpp
// Aus eulerian_riemann_solver.cpp (Zeilen 29–40):
Real ul = -e_ij.dot(state_i.vel_);
Real ur = -e_ij.dot(state_j.vel_);
Real s_l = ul - compressible_fluid_i_.getSoundSpeed(state_i.p_, state_i.rho_);
Real s_r = ur + compressible_fluid_j_.getSoundSpeed(state_j.p_, state_j.rho_);
Real denominator = state_j.rho_ * (s_r - ur) + state_i.rho_ * (ul - s_l);
Real s_star = (state_j.rho_ * ur * (s_r - ur) + state_i.rho_ * ul * (ul - s_l) + state_i.p_ - state_j.p_) / denominator;
```

---

### Snippet 4: Svanbergs MMA (Method of Moving Asymptotes) für 3D-SIMP (aus [`TopOpt_in_PETSc/MMA.cc#L499-L580`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/Optimization_AD/TopOpt_in_PETSc/MMA.cc#L499-L580))
* **Warum wichtig:** Der Goldstandard-Optimierer für Topologieoptimierung (aus deinem TU-Hamburg FOSM-Paper [`ArbitraryFunctionOptimization_s00158-023-03540-w.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/ArbitraryFunctionOptimization_s00158-023-03540-w.pdf)). Baut in `GenSub()` die beweglichen Asymptoten $L_i, U_i$ auf (`asyminit = 0.5, asymdec = 0.7, asyminc = 1.2`) und löst das konvexe Subproblem über einen schnellen Dual-Interior-Point-Löser (`SolveDIP`).
```cpp
// Aus TopOpt_in_PETSc/MMA.cc (Zeilen 499–518):
PetscErrorCode MMA::Update(Vec xval, Vec dfdx, PetscScalar* gx, Vec* dgdx, Vec xmin, Vec xmax) {
    // 1. Konvexes Approximations-Subproblem & Asymptoten L, U aufbauen:
    GenSub(xval, dfdx, gx, dgdx, xmin, xmax);
    // 2. Letzte zwei Design-Stände für Asymptoten-Trend sichern:
    VecCopy(xo1, xo2);
    VecCopy(xval, xo1);
    // 3. Duales Problem per Interior-Point-Methode lösen:
    SolveDIP(xval);
    return 0;
}
```

---

### Snippet 5: Borrvall-Petersson & RAMP Brinkman-Interpolation (aus [`OpenFOAM_base/.../BorrvallPeterssonInterpolation.C#L61-L91`](file:///G:/Datein/Projects/CFDSolver/OpenFOAM_base/openfoam/src/optimisation/adjointOptimisation/adjoint/optimisation/designVariables/topODesignVariables/interpolationFunctions/BorrvallPetersson/BorrvallPeterssonInterpolation.C#L61-L91))
* **Warum wichtig:** Schaltet in jeder Zelle stufenlos und differenzierbar zwischen Fluid und Festkörper um (inklusive exakter Ableitung für den Adjoint-Gradienten).
```cpp
// Aus BorrvallPeterssonInterpolation.C (Zeilen 73 & 88):
res   = arg / (scalar(1) + b * (scalar(1) - arg));
deriv = (b + scalar(1)) / sqr(scalar(1) + b * (scalar(1) - arg));
```

---

### Snippet 6: Mixed-Precision Iterative Refinement (`FP16`/`FP32` innen, `FP64` außen) (aus [`ginkgo/core/solver/ir.cpp#L216-L266`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LinearSolvers_HPC/ginkgo/core/solver/ir.cpp#L216-L266))
* **Warum wichtig:** Die Vorlage für unser **`PrecisionAddon::LowPrecisionBooster`**: Das Residuum $\mathbf{r} = \mathbf{b} - \mathbf{A}\mathbf{x}$ wird in voller `FP64`-Präzision berechnet, der innere Löser (`solver_->apply(residual_ptr, inner_solution)`) rechnet die Korrektur schnell in niedriger Präzision (`FP16`/`FP32`), und das Ergebnis wird auf die `FP64`-Lösung aufaddiert.
```cpp
// Aus ginkgo/core/solver/ir.cpp (Zeilen 248–262):
// 1. Äußeres Residuum r = b - A*x in FP64 aktualisieren (in update_residual)
// 2. Inneres Gleichungssystem A * inner_solution = residual in niedriger Präzision lösen:
inner_solution->fill(zero<ValueType>());
solver_->apply(residual_ptr, inner_solution);
// 3. Korrektur in FP64 aufaddieren: x = x + relaxation_factor * inner_solution
dense_x->add_scaled(relaxation_factor_, inner_solution);
```

---

### Snippet 7: Innen-/Außen-Test & Signed Distance für Millionen CFD-Zellen (aus [`libigl/include/igl/signed_distance.cpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/CAD/libigl/include/igl/signed_distance.cpp) & [`fast_winding_number.cpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/CAD/libigl/include/igl/fast_winding_number.cpp))
* **Warum wichtig:** Entscheidet über Hierarchische Winding-Numbers selbst bei nicht-wasserdichten CAD-Netzen in Millisekunden für jede Gitterzelle $\mathbf{x}_i$, wie weit sie von der Wand entfernt ist ($\psi_i$) und ob sie im Metall ($\gamma_i = 0$) oder im Fluid ($\gamma_i = 1$) liegt.


---

### Snippet 8: Kombinatorische Super-Element-Auswahl, Asymmetrisches Residual Volume & $J_{\text{ENS}}$ (aus [`SuperElements_Db_115554.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/SuperElements_Db_115554.pdf), Stromberg 2023, Kap. 3.3, 5, 6 & Anhang B/C)
* **Warum wichtig:** Ersetzt instabiles geometrisches Cut-Cell-Clipping an Bauteilrändern und SIMP-Isoflächen durch **23 offline mittels Answer Set Programming (Clingo) beweisbar optimal gelöste Hexaeder-Super-Elemente** (über 35 lokalen Kandidatenknoten in $[-1,1]^3$ inkl. 8 Oktanten-Stützknoten $(\pm 0.5, \pm 0.5, \pm 0.5)$, Tab. B.1 & Tab. C.2–C.4, S. 121–155). Garantiert **$\min SJ \ge 0.302$**, **0 Hanging Nodes**, **0 Hanging Edges** (wichtig für quadratische Ansätze!) und assembliert das gesamte Gitter über eine asymmetrische Residual-Volume-Strafe + Mehrheits-Voting in strikt linearer Zeit $\mathcal{O}(n_{\text{elem}})$!
```cpp
// 1. Aspektverhältnis-sensitiver Knoten-Scaled-Jacobian (Stromberg Gl. 3.30, S. 37):
//    Bestraft im Gegensatz zum klassischen SJ auch extreme Streckungen über (max l_k)^3:
double nodal_scaled_jacobian_iso(const Vec3& e1, const Vec3& e2, const Vec3& e3, double max_elem_edge) {
    const double detJ = dot(e1, cross(e2, e3));
    return detJ / (max_elem_edge * max_elem_edge * max_elem_edge + 1e-30);
}

// 2. Element Normalized Scaled Jacobian J_ENS für gemischte Netze (Hex8, Prism6, Pyr5, Tet4)
//    (Lobos 2015 / Stromberg Gl. 3.32, S. 38 + fiktives Basis-Hexaeder gegen invertierte Pyr-Basen):
double element_normalized_sj(double js_min, CellType type) {
    // J_{S,opt}: Hex8 = 1.0, Prism6 = sqrt(3)/2 (0.866025), Tet4 & Pyr5 = sqrt(2)/2 (0.707107)
    const double js_opt = (type == CellType::HEXAHEDRON) ? 1.0 :
                          (type == CellType::WEDGE)      ? 0.8660254037844386 :
                                                           0.7071067811865476;
    if (js_min >  js_opt) return (1.0 + js_opt) - js_min;
    if (js_min < -js_opt) return -(1.0 + js_opt) - js_min;
    return js_min / js_opt;
}

// 3. O(n_elem) Greedy Voting mit quadratischer Unterdeckungs-Strafe gegen Zigzag-Artefakte (Kap. 6.2 & 6.4):
//    R(e, D) = (RV_missing)^2 + RV_excess  (D in 0..255 Bitmaske der 8 Outer Nodes)
uint8_t select_best_superelement_mask(const uint32_t missing_subdomains[256],
                                      const uint32_t excess_subdomains[256]) {
    uint8_t best_mask = 0;
    uint64_t best_cost = UINT64_MAX;
    for (int d = 0; d < 256; ++d) {
        const uint64_t m = missing_subdomains[d];
        const uint64_t cost = m * m + excess_subdomains[d];
        if (cost < best_cost) { best_cost = cost; best_mask = static_cast<uint8_t>(d); }
    }
    return best_mask; // Danach Mehrheits-Voting v(e, N) in {+1, -1} auf allen Precursor-Knoten N!
}
```


---

### Snippet 9: Meshless 3D-Voronoi-Clipping im GPU Shared Memory & Analytische Ableitungen (aus [`MeshlessVoronoiOnGPU_3272127.3275092.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/MeshlessVoronoiOnGPU_3272127.3275092.pdf) & [`VoronoiDiagrams_2404.18629v1.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/VoronoiDiagrams_2404.18629v1.pdf))
* **Warum wichtig:** Da jede Ecke eines generischen konvexen 3D-Polyeders exakt die Valenz 3 (Schnittpunkt von 3 Halbraum-Ebenen $\mathcal{P}_u \cap \mathcal{P}_v \cap \mathcal{P}_w$) hat, speichert Ray et al. (2018) eine komplette 3D-Voronoi-/Laguerre-Zelle rein dual als `float4 P[64]` (Ebenen) und `int3 T[96]` (duale Dreiecke = primale Ecken) lokal pro GPU-Thread (10 Mio. Zellen in 800 ms, 0 Locks!). Und exakt dieses $3\times 3$-System liefert nach Numerow et al. (SIGGRAPH 2024, Gl. 4) sofort die analytische Ableitung $\frac{\partial \mathbf{x}_c}{\partial \mathbf{c}} = \mathbf{A}^{-1}(\frac{\partial \mathbf{b}}{\partial \mathbf{c}} - \frac{\partial \mathbf{A}}{\partial \mathbf{c}}\mathbf{x}_c)$!
```cpp
// 1. Schnittpunkt x_c dreier Bisektor-/Randebenen P_u, P_v, P_w (Ray et al. Sec. 3.2 & Numerow Gl. 4):
//    Für Power-Diagramm (Saatpunkte x_0..x_3, Gewichte w_0..w_3):
//    (x_k - x_0) . x_c = 0.5 * (||x_k||^2 - ||x_0||^2 + w_0 - w_k)   für k in {1, 2, 3}
inline Vec3 intersect_three_planes(const Vec3& n1, double b1,
                                   const Vec3& n2, double b2,
                                   const Vec3& n3, double b3) {
    const Vec3 c23 = cross(n2, n3);
    const double detA = dot(n1, c23); // Mit Melquiond-Pion FP-Filter -> exakt bei |detA| < eps
    return (b1 * c23 + b2 * cross(n3, n1) + b3 * cross(n1, n2)) / detA;
}

// 2. Exakte analytische Sensitivität dx_c / dx_k eines Voronoi-Eckpunkts x_c nach Saatpunkt x_k (k in {1,2,3})
//    aus A * x_c = b  ==>  A * (dx_c / dx_k) = db/dx_k - (dA/dx_k) * x_c = (x_k - x_c)^T * e_k:
inline Mat3 voronoi_vertex_jacobian_wrt_seed_k(const Mat3& A_inv, const Vec3& x_k, const Vec3& x_c, int k_row) {
    // Zeile k_row von (db/dx_k - (dA/dx_k)*x_c) ist (x_k - x_c)^T:
    const Vec3 rhs_row = x_k - x_c;
    return outer_product(A_inv.col(k_row), rhs_row); // dx_c / dx_k in R^{3x3}, C^1-glattes Zellvolumen V_i!
}
```

---

### Snippet 10: Einheitliche Householder-Symmetrie-BC für Vektoren & Tensoren 2. Stufe in CC-FVM (aus [`Demirdzic-2022-...pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/Demirdzic-2022-Symmetryplaneboundaryconditionsforcell-centeredfinite-volumecontinuummechanics.pdf), Gl. 8–22, 34–37)
* **Warum wichtig:** An jeder beliebig orientierten Symmetrieebene (Flächenvektor $\mathbf{s}$, Einheitsnormale $\mathbf{n} = \mathbf{s}/\|\mathbf{s}\|$) steht der Spiegelzell-Verbindungsvektor $\boldsymbol{\Delta} = \overrightarrow{PM} = 2\frac{\mathbf{d}\cdot\mathbf{s}}{\mathbf{s}\cdot\mathbf{s}}\mathbf{s}$ exakt senkrecht auf der Fläche ($\implies$ **Cross-Diffusion ist identisch Null!**). Über den Householder-Reflektor $\mathbf{R} = \mathbf{I} - 2\mathbf{n}\otimes\mathbf{n}$ folgen der exakt diagonaldominante Patankar-Split für Geschwindigkeit $\mathbf{v}$, Strukturverschiebung $\mathbf{u}_s$ sowie den Cauchy-Green-/Spannungstensor $\mathbf{T}$:
```cpp
// 1. Vektor-Diffusionsfluss D_v auf beliebiger Symmetrieebene s (Demirdzic & Cardiff 2022, Gl. 15–16):
//    D_{vi} = D_{vi,ex} - D_{vi,im} * v_{Pi}   (mit d = x_B - x_P, d_dot_s = dot(d, s) > 0)
inline void symmetry_vector_diffusion_split(double gamma_v, const Vec3& s, const Vec3& d, const Vec3& v_P,
                                            Vec3& D_im_diag, Vec3& D_ex_rhs) {
    const double inv_ds = gamma_v / dot(d, s);
    const double s_dot_v = dot(s, v_P);
    for (int i = 0; i < 3; ++i) {
        D_im_diag[i] = inv_ds * (s[i] * s[i]);                       // Positiv auf Matrix-Hauptdiagonale a_P!
        D_ex_rhs[i]  = -inv_ds * (s_dot_v - s[i] * v_P[i]) * s[i];   // Deferred Correction auf RHS b_P
    }
}

// 2. Symmetrischer Tensor 2. Stufe T (z. B. linker Cauchy-Green-Tensor B = F*F^T in Monolithic FSI, Gl. 21–22):
inline double symmetry_tensor_implicit_diag(double gamma_T, const Vec3& s, const Vec3& d, int i, int j) {
    return gamma_T * (s[i] * s[i] + s[j] * s[j]) / dot(d, s);        // Gl. 21: Impliziter Diagonalbeitrag für T_{ij}
}
```

---

### Snippet 11: Exaktes 3D-Swept-Volume & BDF2-DGCL für bewegte Polyeder-Netze (aus [`DiscreteGCL_1709.04788v4.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/DiscreteGCL_1709.04788v4.pdf) / Guillard & Farhat ALE-DGCL)
* **Warum wichtig:** Bewegt sich ein unstrukturiertes 3D-Polyedergitter von $t^n$ nach $t^{n+1}$, ist der Flächenvektor $\mathbf{S}_f(\tau)$ bei linearer Knotenbewegung quadratisch in $\tau \in [0, 1]$. Damit eine konstante Freiströmung $u_\infty$ ohne künstliche Druck-/Massenquellen exakt erhalten bleibt (Audit-H9!), muss das überstrichene Volumen $\Delta V_f^{n,n+1}$ über die **Simpson-Regel** berechnet und in BDF2 mit denselben Zeitschrittgewichten $(\frac{3}{2}, -\frac{1}{2})$ wie die Zeitableitung kombiniert werden:
```cpp
// Exaktes überstrichenes Facettenvolumen dV_f^{n,n+1} in 3D via Simpson-Regel (exakt für quadratisches S_f(tau))
// und BDF2-konsistenter Gittervolumenfluss Vdot_f^{n+1}:
inline double compute_bdf2_dgcl_face_flux(const Vec3& w_f_disp, // Verschiebung dx_f = x_f^{n+1} - x_f^n
                                          const Vec3& Sf_n, const Vec3& Sf_half, const Vec3& Sf_np1,
                                          double dV_f_prev, double dt) {
    const double dV_f_curr = (1.0 / 6.0) * dot(w_f_disp, Sf_n + 4.0 * Sf_half + Sf_np1);
    // BDF2-DGCL: (3*V^{n+1} - 4*V^n + V^{n-1}) / (2*dt) == sum_f Vdot_f^{n+1}
    return (1.5 * dV_f_curr - 0.5 * dV_f_prev) / dt;
}
```

---

### Snippet 12: Linear-Exakter Ebenen-Schnitt $\beta_f$, 6-Range `FaceRanges` & Atomik-freier `CellFaceCSR`-Gather (aus [`MesherAndSolverSol61Max/src/snippets/`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Mesher/MesherAndSolverSol61Max/src/snippets/face_geometry.hpp#L25-L53))
* **Warum wichtig:** Schneidet die Verbindungsgerade $\mathbf{x}(\beta) = \mathbf{x}_P + \beta(\mathbf{x}_N - \mathbf{x}_P)$ mit der **Flächenebene** $(\mathbf{x} - \mathbf{x}_f)\cdot\mathbf{S}_f = 0$ via $\beta_f = \frac{(\mathbf{x}_f - \mathbf{x}_P)\cdot\mathbf{S}_f}{\mathbf{d}_f\cdot\mathbf{S}_f}$ (statt orthogonaler Linienprojektion). Dadurch liegt $\mathbf{m}_f^{\text{skew}} = \mathbf{x}_f - (\mathbf{x}_P + \beta_f\mathbf{d}_f)$ exakt in der Flächenebene und die Kombination aus 2-Punkt-Basisoperator + expliziter Korrektur reproduziert **jedes beliebige lineare Feld $\phi(\mathbf{x}) = \phi_0 + \mathbf{g}\cdot\mathbf{x}$ auf beliebig schiefen 3D-Flächen bis auf Maschinengenauigkeit** (bewiesen in [`reference_test.cpp#L20-L26`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Mesher/MesherAndSolverSol61Max/src/snippets/reference_test.cpp#L20-L26)). Der anschließende `gather_residual`-Kernel sammelt Flüsse deterministisch ohne `atomicAdd` und ohne Ghost-Cell-Speicherkorruption:
```cpp
// 1. Aus face_geometry.hpp (Zeilen 25–53): Linear-exakte Flächengeometrie & expliziter Invalid-Pfad
inline FaceGeometry geometry(Vec3 xp, Vec3 xn, Vec3 xf, Vec3 area,
                             double h_ref, double skew_tol = 1e-12, double non_ortho_tol = 1e-12) {
    FaceGeometry g;
    const Vec3 d = xn - xp;
    const double ds = dot(d, area), d2 = dot(d, d), s2 = dot(area, area);
    if (!(d2 > 0 && s2 > 0 && h_ref > 0)) return g;
    const double cosine = ds / std::sqrt(d2 * s2);
    if (!std::isfinite(cosine) || cosine <= 1e-8) return g; // FaceClass::invalid (keine stille Klammerung!)

    g.beta  = dot(xf - xp, area) / ds;                      // Schnittpunkt Gerade PN mit Flächenebene!
    g.alpha = s2 / ds;                                      // Over-relaxed Leitwert ||S_f||^2 / (d_f . S_f)
    g.skew  = xf - (xp + d * g.beta);                       // Liegt exakt in der Flächenebene (skew . area == 0)
    g.correction    = area - d * g.alpha;                   // Nicht-orthogonaler Korrekturvektor k_f
    g.relative_skew = norm(g.skew) / h_ref;
    g.non_ortho     = norm(g.correction) / std::sqrt(s2);
    g.kind = (g.relative_skew <= skew_tol && g.non_ortho <= non_ortho_tol)
             ? FaceClass::fast : FaceClass::corrected;
    return g;
}

// 2. Aus gather_residual.cu (Zeilen 7–20): Deterministisches, atomikfreies Cell-Gather (nur für owned_cells!)
__global__ void gather_residual(Index owned_cells, CellFaceCSR adjacency,
                                const double* __restrict__ face_flux, double* __restrict__ residual) {
    const Index cell = blockIdx.x * blockDim.x + threadIdx.x;
    if (cell >= owned_cells) return; // Ghost-Zellen (cell >= owned_cells) besitzen keine eigene CSR-Zeile!
    double sum = 0.0;
    for (std::int64_t k = adjacency.offsets[cell]; k < adjacency.offsets[cell + 1]; ++k) {
        sum += adjacency.orientation[k] * face_flux[adjacency.faces[k]]; // orientation in {-1, +1}
    }
    residual[cell] += sum;
}
```

---

### Snippet 13: 4-Quadranten Branchless CUDA FVM-Assemblierung, Kompakte 6%-`MeshCorrectionSoA` & Gradientenfreie Upwind-Deferred-Correction (aus [`SolverGemini4ArgonHighCUDA.md#L17-L225`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/SolverGemini4ArgonHighCUDA.md#L17-L225))
* **Warum wichtig:** Kombiniert das 4-Quadranten-Face-Layout (`Seg 0: Internal Class 0`, `Seg 1: Internal Class 1`, `Seg 2: Halo Class 0`, `Seg 3: Halo Class 1`) mit einer **nur für Seg 1 & Seg 3 (~6 % der Flächen) allokierten `MeshCorrectionSoA`** (spart 94 % Korrekturspeicher über `seg3_corr_offset = b.seg2_end - (b.seg1_end - b.seg0_end)`), strikt getrennten `_x/_y/_z`-Arrays (verhindert 24-Byte-`double3`-Cache-Line-Splits) und **gradientenfreier konvektiver Deferred Correction in Klasse 0** (unbedingte M-Matrix-Diagonaldominanz für beliebige Zell-Péclet-Zahlen ohne Laden von $\nabla\phi$!):
```cpp
// 1. Kompaktes 6%-Offset-Mapping für Segment 1 (Internal Class 1) & Segment 3 (Halo Class 1):
//    In MeshCorrectionSoA liegen Seg 1 [0 .. seg1_count) und Seg 3 [seg1_count .. seg1_count + seg3_count) direkt hintereinander!
int32_t seg1_corr_offset = b.seg0_end;
int32_t seg3_corr_offset = b.seg2_end - (b.seg1_end - b.seg0_end);

// 2. Klasse-0 Kernel mit Upwind-M-Matrix + Gradientenfreier High-Order Deferred Correction (Sec. 2.A & 2.B):
const double m_dot     = fields.m_dot[f];
const double diff_flux = fields.gamma[f] * mesh.alpha[f];
const double m_pos     = fmax(m_dot, 0.0);
const double m_neg     = fmin(m_dot, 0.0);

// Implizite Nebendiagonalen (strikt <= 0 für alle Péclet-Zahlen -> M-Matrix garantiert!):
const double a_PN = m_neg - diff_flux;  // Off-diag (P, N) <= 0
const double a_NP = -m_pos - diff_flux; // Off-diag (N, P) <= 0
sys.val[mesh.csr_off_PN[f]] = a_PN;     // Lock-freier Direkt-Schreibzugriff (keine Binärsuche!)
sys.val[mesh.csr_off_NP[f]] = a_NP;

// Continuity-korrigierter Diagonalbeitrag (a_PP = sum_N |a_PN|, stabil auch bei div(m_dot) != 0 in SIMPLE):
const double a_P_diag = -a_PN;          // = diff_flux - m_neg >= 0
const double a_N_diag = -a_NP;          // = diff_flux + m_pos >= 0

// Explizite konvektive Deferred Correction (nutzt NUR skalare phi_P, phi_N -> lädt KEINE Zellgradienten grad_phi!):
const double phi_P = fields.phi[mesh.owner[f]], phi_N = fields.phi[mesh.neighbor[f]];
const double flux_ho_minus_upw = m_dot * (mesh.beta[f] * phi_N + (1.0 - mesh.beta[f]) * phi_P)
                               - (m_pos * phi_P + m_neg * phi_N);
```

---

### Snippet 14: 2-Stufen MPI/CUDA Halo-Vertrag (`halo_phi` + `halo_grad`) & Tangential-projiziertes Enzyme Seed-Morphing (aus [`halo_schedule.cpp`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Mesher/MesherAndSolverSol61Max/src/snippets/halo_schedule.cpp#L5-L39) & [`MesherAndSolverStep5Preview/src/data/content.ts`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Mesher/MesherAndSolverStep5Preview/src/data/content.ts#L411-L426))
* **Warum wichtig:** Behebt zwei subtile Bugs verteilter GPU-Solver und differenzierbarer Mesher:
  1. Für `halo_corrected`-Flächen (`Segment 3`) reicht der Austausch von $\phi$ allein **nicht** aus, da `correction_flux` auch den Gradienten $(\nabla\phi)_N$ der entfernten Ghost-Zelle benötigt ($\implies$ zweistufiger Halo-Austausch `halo_phi` $\to$ Randgradienten $\to$ `halo_grad` mit `cudaEventSynchronize` vor `MPI_Isend`).
  2. Beim Verschieben von Rand-Saatpunkten entlang des LLVM-Enzyme-Adjoint-Gradienten $\nabla_{\mathbf{x}_{\text{seed}}} J$ hält die Tangentialprojektion $(\mathbf{I} - \mathbf{n}\otimes\mathbf{n})\nabla J$ kombiniert mit einer **Newton-Rückprojektion** auf die SDF-Nullkontur $\psi(\mathbf{x}) = 0$ die Knoten exakt auf gekrümmten CAD-Wänden:
```cpp
// Tangentiale CAD-Wandprojektion + 1-Schritt Newton-Rückprojektion auf die gekrümmte Oberfläche psi(x) = 0:
for (int i = 0; i < M.n_boundary_nodes; ++i) {
    const int idx = M.bnode[i];
    const Vec3 n  = M.sdf_gradient(M.seeds[idx]); // Einheitsnormale n = grad(psi) / ||grad(psi)||
    const Vec3 g{seed_d[3*idx], seed_d[3*idx + 1], seed_d[3*idx + 2]};
    const Vec3 g_tan = g - n * dot(g, n);         // 1. Tangentialprojektion (I - n*n^T)*g
    Vec3 x_trial = M.seeds[idx] - eta * g_tan;    // 2. Tangentialer Schritt
    const double psi_val = M.sdf_eval(x_trial);   // 3. Newton-Korrektur gegen Abdriften bei starker Krümmung:
    M.seeds[idx] = x_trial - psi_val * M.sdf_gradient(x_trial);
}
```

---

### Snippet 15: Rhie-Chow PISO Re-Projektion, Norm-skaliertes `FP32`-AMG & Kombinierter $\eta_{\text{round}}$-Detektor (aus [`SolverSIMPLEPISOChatGPT6SolMax/native/include/continuum.hpp#L248-L271`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/SolverSIMPLEPISOChatGPT6SolMax/native/include/continuum.hpp#L248-L271), [`linear.hpp#L252-L289`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/SolverSIMPLEPISOChatGPT6SolMax/native/include/linear.hpp#L252-L289) & [`KimiK31ProMaxSolverFVM.txt#L414-L426`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/KimiK31ProMaxSolverFVM.txt#L414-L426))
* **Warum wichtig:**
  1. Dämpft Schachbrett-Druckoszillationen auf kollokierten Polyedergittern exakt (verschwindet identisch für jedes lineare Druckfeld $p(\mathbf{x}) = a + \mathbf{b}\cdot\mathbf{x}$!) und wertet in mehrstufigen PISO-Schleifen (`pass > 0`) $\nabla p$ und `rhie_chow_faces` vor jedem weiteren Korrekturschritt neu aus.
  2. Skaliert den `FP64`-Defektvektor $\mathbf{r}$ vor dem Cast auf `float` mit $s = \|\mathbf{r}\|_\infty$ (verhindert `FP32`-Underflow bei kleinen Residuen!) und überwacht den Rundungsboden über den normweisen Rückwärtsfehler $\eta_{\text{round}}$ + den Rekurrenz-Drift alle 5 Krylov-Schritte:
```cpp
// 1. Rhie-Chow Massenstrom (continuum.hpp:248–271): Exakt null Korrektur für lineare Druckfelder p(x) = a + b.x
flow.face_mass[f] = rho * (dot(u_beta, geo.s) - d_f * geo.alpha * ((p_N - p_P) - dot(grad_p_beta, geo.d)));

// 2. Underflow-sichere Norm-Skalierung vor dem FP32-AMG-V-Zyklus (linear.hpp:252–263):
double scale = 0.0;
for (double v : r) scale = std::max(scale, std::abs(v));
if (scale == 0.0) return std::vector<double>(r.size(), 0.0);
std::vector<float> b_fp32(r.size()), x_fp32(r.size(), 0.0f);
for (size_t i = 0; i < r.size(); ++i) b_fp32[i] = static_cast<float>(r[i] / scale);
for (int c = 0; c < cycles; ++c) cycle(0, b_fp32, x_fp32);
for (size_t i = 0; i < r.size(); ++i) out[i] = static_cast<double>(x_fp32[i]) * scale;

// 3. A-posteriori Rundungsboden & Stagnations-Detektor (linear.hpp:277–289):
const double denom = a_inf * x_inf + b_inf + 1e-30;
const double eta_round  = r_inf / denom;
const double fp32_floor = (static_cast<double>(std::numeric_limits<float>::epsilon()) * a_inf * x_inf) / denom;
const bool round_limited = stagnated && (eta_round <= 8.0 * fp32_floor);
```

---

### Snippet 16: AoT Sparse-Chemie-Jacobian, Variabel-$c_p(Y)$ Temperatur-Ableitung & CUB / 32-Cell Shared-Memory GPU Work-Stealing (aus [`continuum_cuda.cu#L325-L331`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/SolverSIMPLEPISOChatGPT6SolMax/native/cuda/continuum_cuda.cu#L325-L331) & [`KimiK31ProMaxSolverFVM.txt#L1294-L1600`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/KimiK31ProMaxSolverFVM.txt#L1294-L1600))
* **Warum wichtig:** Kombiniert die exakte Quotientenregel für temperatur- und zusammensetzungsabhängige Wärmekapazitäten $c_p(\mathbf{Y})$ in der Energie-Zeile der analytischen Jacobi-Matrix mit CUDA-12 Stream-Ordered Compaction (`cub::DeviceSelect::Flagged` + `cudaMallocAsync`) und einem **32-Zellen Shared-Memory Tile-Stealing-Kernel** (reduziert globale Atomic-Zugriffe auf die Work-Queue um den Faktor 32!):
```cpp
// 1. Exakte Temperatur-Zeile d(dT/dt)/dY_j inkl. variabler Mischungs-Wärmekapazität cp(Y) (KimiK31ProMax:1294–1299):
//    d(Tdot)/dY_j = -(1 / (rho * cp)) * sum_k (d(omega_k)/dY_j * h_k) + (sum_k omega_k * h_k) / (rho * cp^2) * cp_j
for (std::size_t j = 0; j < S; ++j) {
    double d_heat_dYj = 0.0;
    for (std::size_t k = 0; k < S; ++k) d_heat_dYj += J[k * (S + 1) + j] * m.enthalpy[k];
    J[S * (S + 1) + j] = -d_heat_dYj / (rho * cp) + (heat_release * m.cp_species[j]) / (rho * cp * cp);
}

// 2. 32-Zellen Shared-Memory Tile Work-Stealing auf der GPU (KimiK31ProMax:1587–1600):
__shared__ int tile_base, tile_cursor, tile_count;
if (threadIdx.x == 0 && tile_cursor >= tile_count) {
    tile_base = atomicAdd(&queue->cursor, 32); // Nur 1 globaler Atomic pro 32 steife Chemie-Zellen!
    tile_count = min(32, queue->count - tile_base);
    tile_cursor = 0;
}
__syncthreads();
int lane = atomicAdd(&tile_cursor, 1);         // Schneller Shared-Memory-Atomic innerhalb des Blocks
if (lane < tile_count) {
    int cell = active[tile_base + lane];
    ros2_integrate_cell(state + cell * stride, rho[cell], dt);
}
```

---

### Snippet 17: Gekoppelter Druck-Geschwindigkeits-IFT-Adjoint (inkl. Rhie-Chow-Mobilität $\partial D_f/\partial\gamma_i$), Analytische 3D-CAD-Rand-Seeds & Complex-Step-Test (aus [`adjoint.hpp#L115-L166`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/SolverSIMPLEPISOChatGPT6SolMax/native/include/adjoint.hpp#L115-L166), [`KimiK31ProMaxSolverFVM.txt#L1380-L1402`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/KimiK31ProMaxSolverFVM.txt#L1380-L1402) & [`verification.cpp#L424-L491`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Mistral4LargeAdjointSolver/cpp/tests/verification.cpp#L424-L491))
* **Warum wichtig:** Auf kollokierten FVM-Gittern hängt nicht nur der Impuls-Bremsterm $\alpha(\gamma_i)\mathbf{u}_i$ von der SIMP-Designvariable $\gamma_i$ ab, sondern über die Hauptdiagonale $a_P(\gamma_i)$ auch die **Rhie-Chow-Flächenmobilität $D_f(\gamma) = V_P / a_P(\gamma_i)$ in der Kontinuitätsgleichung**! Erst mit diesem Zusatzterm + den geschlossenen 3D-Rand-Seeds $(\partial Q/\partial\mathbf{x}_f, \partial Q/\partial\mathbf{S}_f)$ stimmt der Adjoint auf **10–12 signifikante Stellen** mit dem auslöschungsfreien Complex-Step-Test ($h_{\text{cs}} = 10^{-30}$) überein:
```cpp
// 1. Vollständige SIMP-Brinkman-Sensitivität inkl. Rhie-Chow-Kontinuitäts-Kopplung (KimiK31ProMax:1380–1386):
//    dJ/d(gamma_i) = lambda_{u,i} * V_i * d(alpha)/d(gamma_i) * u_i
//                  + sum_{f in i} (lambda_{p,P} - lambda_{p,N}) * (dD_f / d(gamma_i)) * (p_N - p_P)

// 2. Geschlossene 3D-Rand-Sensitivität nach Flächenschwerpunkt x_f und Flächenvektor S_f (KimiK31ProMax:1395–1402):
inline FaceGeometrySeed boundary_geometry_seed(Vec3 xP, Vec3 xf, Vec3 S, Vec3 u, Vec3 ub,
                                               double p, double mu, double lambda_c, Vec3 lambda_u) {
    const Vec3 e = xP - xf;
    const double eS = dot(e, S), S2 = dot(S, S), g = mu * S2 / eS;
    const double lu = dot(lambda_u, u - ub);
    FaceGeometrySeed d;
    d.S   = (lambda_u * p - lambda_c * ub) + ((lu * mu * 2.0 / eS) * S) - ((lu * g / eS) * e);
    d.x_f = (lu * g / eS) * S; // Wird direkt mit dem Differentiable-CAD-DAG dx_f / d(theta_CAD) kontrahiert!
    return d;
}

// 3. Auslöschungsfreier Complex-Step-Taylor-Check mit h_cs = 1e-30 (Mistral4Large verification.cpp:432–445):
std::vector<std::complex<double>> gamma_c(N);
for (int i = 0; i < N; ++i) gamma_c[i] = std::complex<double>(gamma[i], (i == k) ? 1e-30 : 0.0);
const double dJ_dgamma_exact = solve_complex_objective(gamma_c).imag() / 1e-30; // 0 Subtraktions-Auslöschung!
```

---

### Snippet 18: In-Situ Post-Processing (`Paket 3: CFDFLD03`): Trigonometrischer Cardano-$\lambda_2$-Löser & Topologischer Face-Exit Streamline-Walker (aus [`CAEVisualisation2Unknown.txt#L1212-L1377`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/CAEVisualisation2Unknown.txt#L1212-L1377))
* **Warum wichtig:**
  1. Berechnet das **$Q$-Kriterium** $Q = \frac{1}{2}(\|\boldsymbol{\Omega}\|_F^2 - \|\mathbf{S}\|_F^2)$ und das **$\lambda_2$-Wirbelkriterium** (zweitgrößter Eigenwert von $\mathbf{M} = \mathbf{S}^2 + \boldsymbol{\Omega}^2$) numerisch stabil in geschlossener trigonometrischer Cardano-Form pro Zelle.
  2. Verfolgt RK4-/Cash-Karp-Stromlinien über die **exakte Face-Plane-Austrittszeit** $t_{\text{exit}} = \min_{f\in c,\,\mathbf{u}\cdot\mathbf{S}_f > 0} \frac{(\mathbf{x}_f - \mathbf{x})\cdot\mathbf{S}_f}{\mathbf{u}\cdot\mathbf{S}_f}$ direkt von Nachbarzelle zu Nachbarzelle (**null globale BVH-/Octree-Punktsuchen nach dem Seeding!**):
```cpp
// Topologischer Face-Exit-Walker entlang eines Stromlinien-Segments x0 -> x1 (CAEVisualisation2Unknown.txt:1338–1377):
for (uint32_t f : mesh.cell_faces.row((uint32_t)cell)) {
    const Vec3 Sf   = mesh.outward_area(f, cell);
    const double un = dot(dir, Sf);
    if (un <= 1e-14) continue; // Strahl verlässt die Zelle nicht über Fläche f
    const double t  = dot(mesh.face_centroids[f] - x, Sf) / un;
    if (t > eps && t < t_exit) { t_exit = t; exit_face = static_cast<int32_t>(f); }
}
// Direkt über mesh.face_neighbour_cell(exit_face, cell) in O(1) in die Nachbarzelle wechseln!
```

---

### Snippet 19: Zero-Copy `bytemuck` Binärpuffer-View (`CFDGEO01`/`CFDMSH02`/`CFDFLD03`) & Camera-Relative `f64->(f32_hi, f32_lo)` Reverse-Z (aus [`ChatGPT6LunaMaxCAENoSync/reference/rust/src/buffers.rs#L49-L164`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/ChatGPT6LunaMaxCAENoSync/reference/rust/src/buffers.rs#L49-L164) & [`viewport.rs#L17-L50`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/ChatGPT6LunaMaxCAENoSync/reference/rust/src/viewport.rs#L17-L50))
* **Warum wichtig:** Borgt die gemappten Binärpuffer im Rust-Cockpit ohne eine einzige Heap-Allokation via `bytemuck::try_cast_slice` (mit Overflow-sicherer `checked_mul`/`checked_add`-Arithmetik) und verhindert Z-Fighting auf $\Delta y_1 = 10^{-6}\,\text{m}$ dünnen Grenzschichten durch Camera-Relative `f64`-Subtraktion + unendliche Reverse-Z-Projektion (`Near -> 1.0`, `Infinity -> 0.0`, `CompareFunction::GreaterEqual`):
```rust
// 1. Overflow-sicherer Zero-Copy Slice-Cast (buffers.rs:155–164):
fn cast_array<'a, T: bytemuck::Pod>(bytes: &'a [u8], offset: &mut usize, count: usize) -> Result<&'a [T], BufferError> {
    let byte_count = count.checked_mul(std::mem::size_of::<T>()).ok_or(BufferError::Bounds)?;
    let end = offset.checked_add(byte_count).ok_or(BufferError::Bounds)?;
    let slice = bytes.get(*offset..end).ok_or(BufferError::Bounds)?;
    *offset = end;
    bytemuck::try_cast_slice(slice).map_err(|_| BufferError::Alignment)
}

// 2. WebGPU [0, 1] Infinite Reverse-Z Projektionsmatrix (viewport.rs:39–50):
pub fn reverse_z_infinite_projection(vertical_fov: f32, aspect: f32, near: f32) -> glam::Mat4 {
    let f = 1.0 / (vertical_fov * 0.5).tan();
    glam::Mat4::from_cols(
        glam::Vec4::new(f / aspect, 0.0, 0.0, 0.0),
        glam::Vec4::new(0.0, f, 0.0, 0.0),
        glam::Vec4::new(0.0, 0.0, 0.0, -1.0),
        glam::Vec4::new(0.0, 0.0, near, 0.0),
    )
}
```

---

### Snippet 20: WGSL Compute-Shader für 2D Surface-LIC (`@workgroup_size(8,8,1)`), Screen-Space EDL & Perzeptuelle 1D-Oklab-LUT (aus [`surface_lic.wgsl#L17-L47`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/ChatGPT6LunaMaxCAENoSync/reference/shaders/surface_lic.wgsl#L17-L47), [`mesh_inspect.wgsl#L96-L160`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/ChatGPT6LunaMaxCAENoSync/reference/shaders/mesh_inspect.wgsl#L96-L160) & [`colormaps.ts#L32-L98`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Frontend/Qwen27bCockpitCAENoSync/src/fields/colormaps.ts#L32-L98))
* **Warum wichtig:** Faltet ein hochfrequentes Rauschfeld vorwärts und rückwärts entlang des normierten Wandschubspannungs-Tangentenfeldes $\boldsymbol{\tau}_w / \|\boldsymbol{\tau}_w\|$ mit einem exponentiellen Filterkern $\exp(-s \cdot 0.035)$, um Ablöselinien und Wiederanlegepunkte direkt auf der Bauteiloberfläche mit 120 FPS sichtbar zu machen, während `@interpolate(flat)` im Mesh-Inspector garantiert, dass defekte oder `NaN`-Zellen niemals weichgezeichnet werden:
```wgsl
// Vorwärts-/Rückwärts-Streamline-Faltung für Surface-LIC (surface_lic.wgsl:17–47):
fn integrate_direction(origin: vec2<f32>, direction_sign: f32) -> f32 {
    var cursor = origin; var accumulated = 0.0; var weight_sum = 0.0;
    for (var step = 0u; step < settings.steps; step += 1u) {
        let shear = sample_shear(vec2<i32>(cursor));
        let mag = length(shear);
        if (mag < 1e-8) { break; }
        cursor += (shear / mag * direction_sign) * settings.step_length;
        let noise = textureLoad(noise_texture, bounded_pixel(vec2<i32>(cursor * settings.noise_scale)), 0).r;
        let kernel = exp(-f32(step) * settings.step_length * 0.035);
        accumulated += noise * kernel; weight_sum += kernel;
    }
    return select(0.0, accumulated / weight_sum, weight_sum > 0.0);
}
```

---

### Snippet 21: $4\times 4$ Block-Coupled $(\mathbf{u}, p)$ FVM-Assembler für MRF-Coriolis, Moving Walls, Rodrigues-Cyclic & Direct Sub-Face AMI (aus [`coupledMFRSteadyIncFoam-Final.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/coupledMFRSteadyIncFoam-Final.pdf), Mangani, Buchmayr & Darwish 2014, Gl. 5–19)
* **Warum wichtig:** Löst die vier größten Konvergenzkiller segregierter Turbomaschinen-Solver (`simpleFoam`) in einer einzigen $4\times 4$-Blockmatrix:
  1. **Schiefsymmetrischer MRF-Coriolis-Block ($\mathbf{\Omega}\times\mathbf{u}$, §3.1)** direkt auf den 6 Nebendiagonalen von $\mathbf{A}_C^{uu}$ (ohne Zentrifugal-Quellterm dank Absolutgeschwindigkeit $\mathbf{u}$ mit Relativfluss $\dot{V}_r = \dot{V} - (\mathbf{\Omega}\times\mathbf{r}_f)\cdot\mathbf{S}_f$, Gl. 4–6).
  2. **Implizite Tangential-Projektion $\mathbf{I} - \mathbf{n}_b\otimes\mathbf{n}_b$ an rotierenden/bewegten Wänden (Gl. 14–15)**.
  3. **$4\times 4$ Rodrigues-Rotation $\mathbf{A}_{NB} = \mathbf{A}_{NB,\text{geom}}\cdot\mathbf{T}_{NB}$ (Gl. 16–17)** für rotationsperiodische `cyclic`-Patches.
  4. **Direkte Sub-Face-AMI-Kopplung mit Flächengewichten $w_{f_k}$ (Gl. 18–19)** ohne virtuelle Schatten-Zellen ($\implies 6.1\times\text{ bis }35.1\times$ schneller als SIMPLE!):
```cpp
struct alignas(64) Block4x4 { double m[4][4]{}; }; // [0=u, 1=v, 2=w, 3=p]

// 1. Impliziter schiefsymmetrischer MRF-Coriolis-Block (\Omega x u) auf dem Zell-Diagonalblock A_C (§3.1):
inline void add_mrf_coriolis_block(Block4x4& A_C, const double omega[3], double V_C) noexcept {
    const double ox = omega[0] * V_C, oy = omega[1] * V_C, oz = omega[2] * V_C;
    A_C.m[0][1] -= oz; A_C.m[0][2] += oy;
    A_C.m[1][0] += oz; A_C.m[1][2] -= ox;
    A_C.m[2][0] -= oy; A_C.m[2][1] += ox;
}

// 2. Implizite Tangential-Wandschubspannungs-Projektion P = I - n_b (x) n_b an bewegter/rotierender Wand (Gl. 14–15):
inline void add_moving_wall_shear_block(Block4x4& A_C, double b_C[4], double nu_eff,
                                        const double S_b[3], double d_perp, const double u_wall[3]) noexcept {
    const double area = std::sqrt(S_b[0]*S_b[0] + S_b[1]*S_b[1] + S_b[2]*S_b[2]);
    const double n[3] = {S_b[0] / area, S_b[1] / area, S_b[2] / area};
    const double c = (nu_eff * area) / d_perp;
    for (int i = 0; i < 3; ++i) {
        double u_par_i = 0.0;
        for (int j = 0; j < 3; ++j) {
            const double P_ij = (i == j ? 1.0 : 0.0) - n[i] * n[j];
            A_C.m[i][j] += c * P_ij;
            u_par_i     += P_ij * u_wall[j];
        }
        b_C[i] += c * u_par_i;
    }
}

// 3. Direkte implizite Sub-Face-AMI / Interne Face-Assemblierung mit Überlappungsgewicht w_f (Gl. 9, 18–19):
//    Für normale interne Faces ist w_f = 1.0; für AMI-Subfaces ist w_f = w_{f_k} (mit sum_k w_{f_k} == 1.0).
inline void assemble_coupled_subface(Block4x4& A_C, Block4x4& A_NB, double b_C[4],
                                     double w_f, double Vdot_rel, double nu_eff, double rho, double g_f,
                                     const double S_f[3], const double d[3], const double D_rc[3], const double grad_p[3]) noexcept {
    const double wf_V = w_f * Vdot_rel;
    const double dS   = d[0]*S_f[0] + d[1]*S_f[1] + d[2]*S_f[2];
    const double S2   = S_f[0]*S_f[0] + S_f[1]*S_f[1] + S_f[2]*S_f[2];
    const double c_C  = std::max(wf_V, 0.0), c_NB = -std::max(-wf_V, 0.0), diff = w_f * nu_eff * (S2 / dS);
    for (int i = 0; i < 3; ++i) {
        A_C.m[i][i]  += c_C  + diff;                A_NB.m[i][i] += c_NB - diff;
        A_C.m[i][3]  += w_f * (1.0 - g_f) * S_f[i] / rho; A_NB.m[i][3] += w_f * g_f * S_f[i] / rho; // A^{up}
        A_C.m[3][i]  += w_f * (1.0 - g_f) * S_f[i];       A_NB.m[3][i] += w_f * g_f * S_f[i];       // A^{pu}
    }
    const double a_pp = w_f * (S_f[0]*D_rc[0]*S_f[0] + S_f[1]*D_rc[1]*S_f[1] + S_f[2]*D_rc[2]*S_f[2]) / dS;
    A_C.m[3][3] += a_pp; A_NB.m[3][3] -= a_pp; // Rhie-Chow A^{pp} (Gl. 19)
    for (int i = 0; i < 3; ++i) b_C[3] += (w_f * S_f[i] * D_rc[i] - a_pp * d[i]) * grad_p[i]; // N_k . grad_p (Gl. 18)
}
```

---

### Snippet 22: Block-Dreiecks-PCD-Schur-Vorkonditionierer ($\rho_2/\rho_1 = \mu_2/\mu_1 = 10^6$) & Direkte STEP-NURBS-Kontrollpunkt-Adjoint-Kontraktion (aus [`Coupled_Solver_1-s2.0-S0045793023002207-main.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/Coupled_Solver_1-s2.0-S0045793023002207-main.pdf), El Ouafa et al. 2023, Gl. 19–21, Alg. 2 & [`CAD_Optimization_1-s2.0-S0045793011000508-main.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/CAD_Optimization_1-s2.0-S0045793011000508-main.pdf), Yu & Müller 2011, Gl. 7–11)
* **Warum wichtig:**
  1. **El Ouafa et al. (2023, Alg. 2):** Vorkonditioniert das monolithische Sattelpunktsystem über das zweiphasige *Pressure Convection-Diffusion (PCD)*-Schur-Komplement $\hat{S}_{PCD}^{-1} = (M_p^{(1/\mu)})^{-1} + (A_p^{(1/\rho)})^{-1}(N_p^{(1)} + \Delta t^{-1}M_p^{(1)})(M_p^{(1)})^{-1}$ und eine **Ordnung-0 Block-Gauss-Seidel-Rückwärtseinsetzung** auf $(F_{ww}, F_{vv}, F_{uu})$ mit insgesamt nur **4 skalaren AMG-V-Zyklen pro Aufruf** (skaliert bis 1,1 Mrd. Zellen bei Dichte-/Viskositätssprüngen von $10^6$).
  2. **Yu & Müller (2011, Gl. 7–11):** Kontrahiert für beliebige importierte ISO-STEP-NURBS-Flächen die FVM-Oberflächensensitivität $\frac{\mathrm{d}L}{\mathrm{d}\mathbf{X}_B}$ über $\frac{\partial\mathbf{X}_s(u,v)}{\partial\mathbf{P}_{i,j}} = R_{i,j}(u,v)\mathbf{I}_3$ lokal im aktiven Knotenintervall $(\text{span}_u, \text{span}_v)$ in $\mathcal{O}(pq)$ (**0,24 s statt 3 h CATIA-FD, 0 künstliche Gradientenglättung!**):
```cpp
// 1. Zweiphasiges PCD Schur-Komplement S_PCD^-1 * z_p (El Ouafa et al. 2023, Gl. 20–21 & Alg. 2 Zeilen 2–7):
for (size_t i = 0; i < N; ++i) {
    rp_visc[i] = (mu_eff[i] / vol_p[i]) * z_p[i]; // (M_p^{(1/mu)})^{-1} * z_p  (Stokes-/Hochviskos-Zweig)
    rp_mass[i] = (1.0       / vol_p[i]) * z_p[i]; // (M_p^{(1)})^{-1} * z_p
}
apply_pressure_convection_Np(rp_mass.data(), rp_conv.data()); // N_p^{(1)} * rp_mass
for (size_t i = 0; i < N; ++i) rp_conv[i] += dt_inv * z_p[i]; // + dt^{-1} * M_p^{(1)} * (M_p^{(1)})^{-1} * z_p
amg_Ap_inv_rho.v_cycle(rp_conv.data(), rp_inert.data());      // 1 AMG-V-Zyklus auf div(rho^{-1} grad phi)
for (size_t i = 0; i < N; ++i) r_p[i] = rp_inert[i] + rp_visc[i];
// Danach: z_u -= B_p^T * r_p und 3 skalare AMG-V-Zyklen rückwärts auf F_ww -> F_vv -> F_uu (Block-Gauss-Seidel)!

// 2. Lokale STEP-NURBS-Kontrollpunkt-Adjoint-Kontraktion dL/dP_{i,j} += R_{i,j}(u,v) * dL/dX_B (Yu & Müller Gl. 7–11):
for (int iu = 0; iu <= p; ++iu) {
    const int i = span_u - p + iu;
    for (int iv = 0; iv <= q; ++iv) {
        const int idx = i * n_ctrl_v + (span_v - q + iv);
        const double R_ij = (Nu[iu] * Nv[iv] * W[idx]) / W_sum; // Rationale NURBS-Basis (Gl. 8)
        dL_dP[idx].x += R_ij * dL_dXB.x;
        dL_dP[idx].y += R_ij * dL_dXB.y;
        dL_dP[idx].z += R_ij * dL_dXB.z;
    }
}
```

---

### Snippet 23: Mimetischer Polyeder-Hodge-Stern $\mathbf{M}_P$ (MFD/VEM) & Port-Hamiltonscher Dirac-Kopplungsvertrag (aus [`literature_survey_2026.md` §10.1–§10.2](file:///G:/Datein/Projects/CFDSolver/resources/papers/literature_survey_2026.md#L634))
* **Warum wichtig:**
  1. **Mimetische Polyeder-Stabilisierung (Brezzi, Buffa & Lipnikov):** Liefert für jede noch so stark verzerrte Cut-Cell oder Mosaic-Polyederzelle $P$ ($m$ Flächen) rein aus den vorhandenen Größen $(\mathbf{S}_{P,f}, \mathbf{x}_f - \mathbf{x}_P, V_P)$ eine **garantiert symmetrisch positiv definite ($m\times m$)-Leitwertmatrix $\mathbf{M}_P \succ 0$**, die für jedes lineare Feld exakt ist ($\mathbf{M}_P \mathbf{R}_P = \mathbf{N}_P \mathbf{K}_P$).
  2. **Port-Hamiltonscher Dirac-Port $(e, f)$:** Erzwingt an jeder Modulgrenze (FSI, CHT, Batterie, MHD) leistungskonjugierte Paare ($\dim(e\cdot f) = [\text{W}] = [1,2,-3,0,0,0,0]$) mit $e_A = e_B, f_A + f_B = 0 \implies \frac{\mathrm{d}\mathcal{H}_{\text{tot}}}{\mathrm{d}t} \le 0$ (unbedingte Kopplungs-Stabilität!):
```cpp
// 1. Mimetischer lokaler (m x m)-Leitwert-Eintrag M_P(f1, f2) für verzerrte Klasse-1-Polyeder (Lipnikov et al. 2014):
//    N_P[f] = S_{P,f} (äußerer Flächenvektor), R_P[f] = x_f - x_P, G = (R_P^T * R_P)^{-1} in R^{3x3}:
inline double mimetic_polyhedral_conductance_entry(
    int f1, int f2, double V_P, double kappa_iso,
    const Vec3* N_P, const Vec3* R_P, const Mat3& RtR_inv) noexcept
{
    const double consistency = (kappa_iso / V_P) * dot(N_P[f1], N_P[f2]); // (1/V_P) * N_P * K_P * N_P^T
    const double gamma_P     = (3.0 * kappa_iso) / std::cbrt(V_P);        // tr(K_P) / V_P^{1/3}
    const double proj_f1_f2  = (f1 == f2 ? 1.0 : 0.0) - dot(R_P[f1], RtR_inv * R_P[f2]);
    return consistency + gamma_P * proj_f1_f2; // Garantiert SPD (M_P > 0) und exakt für lineare Felder!
}

// 2. Port-Hamiltonscher Dirac-Kopplungs-Check (van der Schaft & Kotyczka):
//    Prüft, dass Effort e und Flow f exakt die SI-Dimension Leistung [W] = [1, 2, -3, 0, 0, 0, 0] ergeben
//    und die verlustfreie Dirac-Bilanz e_A * f_A + e_B * f_B == 0 (+ Dämpfung R_diss >= 0) erfüllen:
constexpr bool verify_port_hamiltonian_power_pair(const int8_t dim_effort[7], const int8_t dim_flow[7]) noexcept {
    constexpr int8_t kWattDim[7] = {1, 2, -3, 0, 0, 0, 0}; // [kg * m^2 * s^-3] = [W]
    for (int i = 0; i < 7; ++i) {
        if (dim_effort[i] + dim_flow[i] != kWattDim[i]) return false;
    }
    return true;
}
```

---

### Snippet 24: Anderson Acceleration `AA(m)` für SIMPLE/CHT & Unbedingt positives Modified Patankar-Chemie-Update (MPRK) (aus [`literature_survey_2026.md` §10.5](file:///G:/Datein/Projects/CFDSolver/resources/papers/literature_survey_2026.md#L675))
* **Warum wichtig:**
  1. **Anderson Acceleration `AA(m)` (Walker & Ni 2011; Pollock & Rebholz 2019):** Beschleunigt segregierte Fixpunkt-Schleifen (`SIMPLE`, partitioniertes `CHT`/`FSI`) durch eine winzige $m\times m$ Least-Squares-Extrapolation ($m \approx 5$) der letzten Residuen $\mathbf{f}_k = \mathcal{G}(\mathbf{x}_k) - \mathbf{x}_k$ um **Faktor $2.5\times\text{ bis }4\times$** komplett ohne Änderung der FVM-Matrixassemblierung.
  2. **Modified Patankar (Burchard, Deleersnijder & Meister):** Gewichtet in steifen Produktions-Destruktions-Systemen $\dot{Y}_k = \sum_j p_{kj} - \sum_j d_{kj}$ ($p_{kj} = d_{jk} \ge 0$) die Terme implizit mit $\frac{Y_j^{n+1}}{Y_j^n}$ und garantiert damit **strikte Positivität ($Y_k^{n+1} > 0$) und exakte Massenerhaltung ($\sum_k Y_k^{n+1} \equiv \sum_k Y_k^n = 1$) für jedes $\Delta t > 0$** ohne künstliches Renormierungs-Clipping:
```cpp
// 1. Modified Patankar-Euler Matrix-Assemblierung M * Y^{n+1} = Y^n (Burchard et al., strikte M-Matrix!):
//    Für p_{kj} >= 0 (Produktion von k aus j) und d_{kj} = p_{jk} >= 0 (Destruktion von k nach j):
inline void assemble_modified_patankar_system(
    int Ns, double dt, const double* Y_n, const double* p_matrix, double* M_out) noexcept
{
    for (int k = 0; k < Ns; ++k) {
        double diag_sum = 1.0;
        const double inv_Yk = 1.0 / std::max(Y_n[k], 1e-300);
        for (int j = 0; j < Ns; ++j) {
            if (j == k) continue;
            const double d_kj = p_matrix[j * Ns + k]; // Destruktion von k -> Produktion von j
            const double p_kj = p_matrix[k * Ns + j]; // Produktion von k <- Destruktion von j
            diag_sum          += dt * d_kj * inv_Yk;
            M_out[k * Ns + j]  = -dt * p_kj / std::max(Y_n[j], 1e-300); // Off-Diag <= 0
        }
        M_out[k * Ns + k] = diag_sum; // Spaltensumme jeder Spalte j ist exakt 1.0 ==> sum_k Y_k^{n+1} == sum_k Y_k^n!
    }
}
```

---

### Snippet 25: Stetige quadratische Prismen-Jacobi-Schranke $\min_{t\in[0,1]}\det\mathbf{J}(t)$, Pyramiden-Basis-Faltungstest & Exakte Dreiecks-Abwicklungs-Geodäte im `FaMesh` (aus [`BoundaryLayerMeshing1GPTAstra62max/engine/geometry.hpp#L185-L204`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Mesher/BoundaryLayerMeshing1GPTAstra62max/engine/geometry.hpp#L185-L204), [`fa_mesh.hpp#L54-L70`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Mesher/BoundaryLayerMeshing1GPTAstra62max/engine/fa_mesh.hpp#L54-L70) & [`BoundaryLayerMeshing2MistralLarge4high/mesher/quality.h#L51-L64`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Mesher/BoundaryLayerMeshing2MistralLarge4high/mesher/quality.h#L51-L64))
* **Warum wichtig:**
  1. **Stetige Prismen-Schranke (`GPTAstra62max`):** Ein verdrilltes Grenzschicht-Prisma kann an Boden ($t=0$) und Deckel ($t=1$) $\det\mathbf{J} > 0$ besitzen und trotzdem bei $t^* = -B/(2A) \in (0,1)$ invertieren! Die exakte Auswertung des quadratischen Polynoms $\det\mathbf{J}_i(t) = At^2 + Bt + C$ schließt jede innere Selbstüberschneidung analytisch aus.
  2. **Exakte Geodäten-Abwicklung (`GPTAstra62max`):** Klappt benachbarte Wanddreiecke um ihre gemeinsame Kante $\mathbf{t}$ in eine Ebene auf und berechnet exakte geodätische Abstände und Dihedral-Krümmungstensoren für den 2D-Wandfilm (`faMesh`).
```cpp
// 1. Stetige quadratische Prismen-Jacobi-Schranke über die gesamte Schichtdicke t in [0, 1] (geometry.hpp:185-204):
inline double prismJacobianBound(const Points &p, const Ids &v) {
    Vec a = p[v[1]] - p[v[0]], b = p[v[2]] - p[v[0]], at = p[v[4]] - p[v[3]], bt = p[v[5]] - p[v[3]];
    double result = 1.0;
    for (int i = 0; i < 3; i++) {
        Vec d = p[v[i + 3]] - p[v[i]], da = at - a, db = bt - b;
        double A = det(da, db, d), B = det(da, b, d) + det(a, db, d), C = det(a, b, d);
        double m = std::min(C, A + B + C);
        if (A > 0.0) {
            double t = -B / (2.0 * A);
            if (t > 0.0 && t < 1.0) m = std::min(m, (A * t + B) * t + C); // Inneres Minimum t* in (0,1)!
        }
        double denom = std::max(a.norm(), at.norm()) * std::max(b.norm(), bt.norm()) * d.norm();
        result = std::min(result, denom > 0.0 ? m / denom : -1.0);
    }
    return result;
}

// 2. Exakte Dreiecks-Abwicklungs-Geodäte & symmetrischer Dihedral-Krümmungstensor im FaMesh (fa_mesh.hpp:54-70):
Vec v = p[ed.b] - p[ed.a], t = v.unit();
Vec a = f.c - p[ed.a], b = g.c - p[ed.a];
double u = a.dot(t), w = b.dot(t);
double h = (a - t * u).norm(), k = (b - t * w).norm(), crossing = (u * k + w * h) / (h + k);
ed.distance = (crossing >= 0.0 && crossing <= v.norm())
    ? std::hypot(u - w, h + k)
    : std::min(a.norm() + b.norm(), (f.c - p[ed.b]).norm() + (g.c - p[ed.b]).norm());
double theta = std::atan2(t.dot(f.n.cross(g.n)), f.n.dot(g.n));
Vec m = ed.le.unit();
for (int r = 0; r < 3; r++)
    for (int c = 0; c < 3; c++)
        f.curvature[3 * r + c] += 0.5 * v.norm() * theta * m[r] * m[c] / f.area;
```

---

### Snippet 26: Implizite WLS-Gradienten-Einbettung in die FVM-Systemmatrix $\mathbf{A}$ (Konvergenz in 1 Solve ohne Picard-Lagging!) & Skilling 3D-Hilbert + AMIPS (aus [`FVMVerificationEngine1Inkling2Small/engine/assembly.h#L206-L235`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Mesher/FVMVerificationEngine1Inkling2Small/engine/assembly.h#L206-L235) & [`Fable52high.txt`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Fable52high.txt))
* **Warum wichtig:**
  1. **Implizite WLS-Einbettung (`Inkling2Small`):** Drückt den WLS-Zellgradienten als exakte Linearkombination $(\nabla\phi)_c = \sum_j \mathbf{L}_{c,j}\phi_j + \mathbf{t}_c$ aus und assembliert die Skewness- und Nicht-Orthogonalitäts-Korrektur $\mathbf{c}_f \cdot \frac{1}{2}(\mathbf{L}_{P,j} + \mathbf{L}_{N,j})$ mit $\mathbf{c}_f = \dot{m}_f\mathbf{m}_f^{\text{skew}} - \Gamma\mathbf{k}_f^{\text{corr}}$ **direkt in die Matrix $\mathbf{A}$**. Dadurch konvergiert das System selbst bei $47.7^\circ$ Nicht-Orthogonalität in **einem einzigen linearen Solve ohne Picard-Schleife** ($p_{\text{obs}} = 1.9586$) und besitzt eine exakte Transponierte $\mathbf{A}^T$ für den Diskreten Adjoint ($1.14\times 10^{-14}$ Fehler gegen Complex-Step!).
  2. **AMIPS Tetraeder-Qualitätsenergie (`Fable52high.txt:11080-11099`):** $\text{AMIPS}(\mathbf{J}) = \operatorname{tr}(\mathbf{J}^T\mathbf{J})/(\det\mathbf{J})^{2/3} \ge 3$ für den Crash-Flight-Recorder:
```cpp
// 1. Implizite Einbettung der WLS-Gradientengewichte L_{P,j}, L_{N,j} für m_skew und k_corr in Matrix A (assembly.h:206-235):
const T aPP = m * (T)(1.0 - beta) + gamma * (T)alpha;
const T aPN = m * (T)beta - gamma * (T)alpha;
const std::array<T, 3> cvec{m * (T)mSkew.x - gamma * (T)kCorr.x,
                            m * (T)mSkew.y - gamma * (T)kCorr.y,
                            m * (T)mSkew.z - gamma * (T)kCorr.z};
for (int j : neighbor_stencil_union_PN) {
    std::array<double, 3> lp{0, 0, 0}, ln{0, 0, 0};
    bool hp = false, hn = false;
    LvecOf<T>(G, P, j, lp, hp);
    LvecOf<T>(G, N, j, ln, hn);
    const T corr = cvec[0] * (T)(0.5 * (lp[0] + ln[0]))
                 + cvec[1] * (T)(0.5 * (lp[1] + ln[1]))
                 + cvec[2] * (T)(0.5 * (lp[2] + ln[2]));
    const T valP = (j == P ? aPP : T(0)) + (j == N ? aPN : T(0)) + corr;
    add(P, j,  valP);
    add(N, j, -valP);
}
```

---

### Snippet 27: Geschlossene quadratische Peng-Robinson-EOS in $w = \sqrt{T}$, All-Mach Low-Mach HLLC & OPMIS Wendland-$C^2$ MLS-Transfer (aus [`MultiphaseCompressible1PGT62SolMax/native/physics.hpp#L44-L93`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/MultiphaseCompressible1PGT62SolMax/native/physics.hpp#L44-L93), [`#L200-L235`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/MultiphaseCompressible1PGT62SolMax/native/physics.hpp#L200-L235) & [`hybrid.hpp#L50-L92`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/MultiphaseCompressible1PGT62SolMax/native/hybrid.hpp#L50-L92))
* **Warum wichtig:**
  1. **Exakte Newton-freie Peng-Robinson-Inversion (`GPT62SolMax`):** Da im Peng-Robinson-Real-Gas-Modell sowohl $p(v, w)$ als auch die innere Energie $e(v, w)$ **exakte quadratische Funktionen in $w = \sqrt{T}$** sind, löst `positive_root` sowohl `from_p(rho, p)` als auch `from_e(rho, e)` geschlossen in $\mathcal{O}(1)$ auf $2.22\times 10^{-16}$ genau!
  2. **All-Mach Low-Mach-vorkonditioniertes HLLC:** Skaliert nur den akustischen Geschwindigkeitssprung im Stern-Druck über $\Delta p^* = (\beta - 1)\frac{\alpha_L\alpha_R}{\alpha_L+\alpha_R}(v_L - v_R)$ mit Schocksensor $\beta = \max(\text{Ma}_{\text{loc}}, \text{sensor}) \in [10^{-3}, 1]$ (99,76 % Akustikpuls-Erhaltung + exakte Sod-Stoßfronten!).
```cpp
// 1. Geschlossene quadratische Peng-Robinson-Inversion in w = sqrt(T) via Citardauq-Formel (physics.hpp:55-93):
CB_HD inline double positive_root(double a, double b, double c) {
    const double d = b * b - 4.0 * a * c;
    if (!(d >= 0.0) || !(a > 0.0)) return -1.0;
    const double root = ::sqrt(d);
    return (b >= 0.0) ? (b + root > 0.0 ? -2.0 * c / (b + root) : -1.0) : (-b + root) / (2.0 * a);
}
// Inversion aus (rho, p):
// w = positive_root(t.R/(t.v - t.b) - sq(t.B)/t.den, 2*t.A*t.B/t.den, -sq(t.A)/t.den - p);
// Inversion aus (rho, e):
// w = positive_root(t.cv, t.A*t.B*t.I, -sq(t.A)*t.I - e);

// 2. All-Mach Low-Mach-Korrektur im HLLC-Riemann-Löser (physics.hpp:226-232):
if (scheme == Scheme::AllMach) {
    const double sensor = clip(6.0 * ::fabs(l.p - r.p) / min(l.rho * sq(l.c), r.rho * sq(r.c)), 0.0, 1.0);
    const double beta   = max(beta_hllc(l, r, floor), sensor);
    const double dp     = (beta - 1.0) * (al * ar / (al + ar)) * (vl - vr);
    f.m += n * dp;
    f.E += sm * dp;
}
```

---

### Snippet 28: Exakte 3D Swept-Volume Simpson-BDF2-DGCL-Quadratur & 4-Stufen Hatchard-Spotnitz Thermal-Runaway mit SEI-Tunnelbarriere $t_{\text{SEI}}$ (aus [`MultiphysicsModules2GPT61SolMax/public/solver/cluster_c.cpp#L510-L561`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/MultiphysicsModules2GPT61SolMax/public/solver/cluster_c.cpp#L510-L561) & [`MultiphysicsModules1GeminiArgon4High/cpp/cluster_c_multiphysics.cpp#L419-L476`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/MultiphysicsModules1GeminiArgon4High/cpp/cluster_c_multiphysics.cpp#L419-L476))
* **Warum wichtig:**
  1. **Exaktes 3D-Swept-Volume für rotierende/deformierende Polyederflächen (`GPT61SolMax`):** Bei linearer Knotenbewegung über $[t^n, t^{n+1}]$ ist der Dreiecks-Flächenvektor $\mathbf{S}(\xi)$ quadratisch in $\xi\in[0,1]$, sodass die **Simpson-Regel $\frac{\mathbf{S}_0 + 4\mathbf{S}_{1/2} + \mathbf{S}_1}{6}$ das überstrichene Volumen auf Maschinenpräzision ($1.21\times 10^{-17}\,\text{m}^3/\text{s}$) exakt integriert**!
  2. **4-Stufen Hatchard-Spotnitz Batterie-Thermal-Runaway (`GeminiArgon4High`):** Beinhaltet in Stufe 2 (Anode-Elektrolyt) die physikalische **SEI-Tunnelbarriere $\exp(-t_{\text{SEI}}/t_{\text{SEI},0})$** mit wachsender Schichtdicke $t_{\text{SEI}}^{n+1} = t_{\text{SEI}}^n + \Delta t R_{\text{ne}}$ und die autokatalytische Kathoden-Slack-Variable $1 - \alpha_{\text{pe}}$:
```cpp
// 1. Exakte 3D Swept-Volume Simpson-Quadratur für ein bewegtes Flächendreieck (a,b,c) -> (A,B,C) (cluster_c.cpp:510-517):
inline double triangle_sweep(Vec a, Vec b, Vec c, Vec A, Vec B, Vec C) noexcept {
    const Vec velocity_integral = ((A - a) + (B - b) + (C - c)) / 3.0;
    const Vec S0 = cross(b - a, c - a) * 0.5;
    const Vec S1 = cross(B - A, C - A) * 0.5;
    const Vec Sm = cross((b + B - a - A) * 0.5, (c + C - a - A) * 0.5) * 0.5;
    return dot(velocity_integral, (S0 + Sm * 4.0 + S1) / 6.0); // Exakt für beliebige 3D-Rotation & Streckung!
}

// 2. Stufe 2 (Anode mit SEI-Tunneling t_SEI) & Stufe 3 (Autokatalytische Kathode via 1 - alpha_pe) (cluster_c_multiphysics.cpp:427-444):
const double t_sei_old = std::max(p_.t_SEI_0, state.t_SEI[c]);
const double k_ne      = p_.A_ne * std::exp(-p_.E_ne / (p_.R_u * Tc)) * std::exp(-t_sei_old / p_.t_SEI_0);
const double c_ne_new  = state.c_ne[c] / (1.0 + dt * k_ne);
state.t_SEI[c]         = t_sei_old + dt * ((state.c_ne[c] - c_ne_new) / dt);

const double a_old           = std::clamp(state.alpha_pe[c], 1e-6, 1.0 - 1e-9);
const double prod_rate       = k_pe * std::pow(a_old, p_.m_pe1) * std::pow(1.0 - a_old, p_.m_pe2);
const double one_minus_a_new = (1.0 - a_old) / (1.0 + dt * prod_rate / std::max(1e-12, 1.0 - a_old));
state.alpha_pe[c]            = std::clamp(1.0 - one_minus_a_new, a_old, 1.0);
```

---

### Snippet 29: Analytische Rang-1 Forchheimer-Jacobi-Matrix, Aitken-$\Delta^2$ Robin-Robin CHT & $S_8/S_{16}$ fvDOM-Strahlung mit Spiegel-Reflexion (aus [`Turbulence3GPT6LunaMax/cpp/include/cluster_a/cluster_a.hpp#L489-L511`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Turbulence3GPT6LunaMax/cpp/include/cluster_a/cluster_a.hpp#L489-L511), [`Turbulence2ClaudeHaiku55med/cpp/cluster_a.hpp#L429-L462`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Turbulence2ClaudeHaiku55med/cpp/cluster_a.hpp#L429-L462) & [`Turbulence2GLM53max/src/cpp/cluster_a_radiation.hpp#L161-L274`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Turbulence2GLM53max/src/cpp/cluster_a_radiation.hpp#L161-L274))
* **Warum wichtig:**
  1. **Exakte Fréchet-Ableitung der anisotropen Forchheimer-Senke (`Turbulence3GPT6LunaMax`):** Liefert für unseren $4\times 4$ Block-Coupled Solver neben $\mu\mathbf{D} + \frac{1}{2}\rho|\mathbf{u}|\mathbf{F}$ auch den exakten Rang-1-Tangentenbeitrag $\frac{1}{2}\rho\frac{(\mathbf{F}\mathbf{u})\otimes\mathbf{u}}{|\mathbf{u}|}$.
  2. **Aitken-$\Delta^2$ Robin-Robin CHT (`Turbulence2ClaudeHaiku55med`):** Konvergiert partitioniertes Fluid-Solid-CHT über $w_k = -w_{k-1}\frac{r_{k-1}}{r_k - r_{k-1}}$ in **3 Iterationen auf $8.79\times 10^{-11}\,\text{K}$** an die monolithische Lösung!
```cpp
// 1. Exakte 3x3 Tangenten-Jacobi-Matrix der anisotropen Darcy-Forchheimer-Senke (cluster_a.hpp:491-510):
const double speed = norm(velocity);
const Vec3   Fu    = matVec(forchheimerTensor, velocity);
for (std::size_t i = 0; i < 3; ++i) {
    for (std::size_t j = 0; j < 3; ++j) {
        implicitJacobian[i][j] = mu * darcyTensor[i][j]
            + 0.5 * rho * (speed * forchheimerTensor[i][j] + (speed > 1e-12 ? Fu[i] * velocity[j] / speed : 0.0));
    }
}

// 2. Aitken-Delta^2 dynamische Relaxationsbeschleunigung für partitioniertes Robin-Robin-CHT (cluster_a.hpp:457-460):
const double r = T_solid_interface_new - x_trace;
if (it > 0 && std::abs(r - rPrev) > 1e-300) {
    w_aitken = -w_aitken * rPrev / (r - rPrev);
}
rPrev    = r;
x_trace += w_aitken * r;
```

---

### Snippet 30: Unterrelaxations- & Zeitschritt-Konsistentes Rhie-Chow (Moukalled/Mangani/Darwish) & Zweistufiger `CPR` (Constrained Pressure Residual) Block-Vorkonditionierer (aus [`literature_survey_2026.md` §9.23](file:///G:/Datein/Projects/CFDSolver/resources/papers/literature_survey_2026.md#L628))
* **Warum wichtig:**
  1. **Konsistente Rhie-Chow-Flächengeschwindigkeit (Moukalled, Mangani & Darwish 2016, Kap. 15.6 & 18):** Verhindert, dass der konvergierte stationäre Zustand in gekoppelten oder segregierten Lösern vom Unterrelaxationsfaktor $\alpha_u$ oder vom Zeitschritt $\Delta t$ abhängt.
  2. **Zweistufiger `CPR`-Vorkonditionierer für Reaktive & Multiphysik-Systeme ($M = 10\text{–}50$ DOFs/Zelle):** Kombiniert innerhalb von Matrix-Free Enzyme-JFNK (`FGMRES`) **1 skalaren AMG-V-Zyklus** auf der Quasi-IMPES-Druckmatrix $\mathbf{A}_{pp}^{\text{CPR}} = \mathbf{R}_p^T\mathcal{J}\mathbf{P}_p$ mit **1 hochparallelen zelllokalen Block-Jacobi/BILU(0)-Sweep** auf allen Transport- und Reaktionsgleichungen:
```cpp
// 1. Unterrelaxations- und Zeitschritt-konsistenter Rhie-Chow-Flächenfluss (Moukalled, Mangani & Darwish Kap. 15.6 & 18):
inline Vec3 consistent_rhie_chow_face_velocity(
    Vec3 u_bar_k, Vec3 u_f_km1, Vec3 u_bar_km1, Vec3 u_f_old_n, Vec3 u_bar_old_n,
    Vec3 D_bar_f, Vec3 grad_p_f, Vec3 grad_p_bar_f,
    double alpha_u, double rho_f, double V_f, double dt, double a_P_bar_f) noexcept
{
    const Vec3 dp_diss    = {D_bar_f.x * (grad_p_f.x - grad_p_bar_f.x),
                             D_bar_f.y * (grad_p_f.y - grad_p_bar_f.y),
                             D_bar_f.z * (grad_p_f.z - grad_p_bar_f.z)};
    const Vec3 urf_corr   = (1.0 - alpha_u) * (u_f_km1 - u_bar_km1);
    const Vec3 dt_corr    = ((rho_f * V_f) / std::max(dt * a_P_bar_f, 1e-300)) * (u_f_old_n - u_bar_old_n);
    return u_bar_k - dp_diss + urf_corr + dt_corr; // Im Fixpunkt u^{(k)} == u^{(k-1)} == u^n exakt unabhängig von alpha_u & dt!
}

// 2. Zweistufiger CPR (Constrained Pressure Residual) Rechts-Vorkonditionierer M_CPR^{-1} * r innerhalb von Matrix-Free JFNK:
//    Stufe 1: Quasi-IMPES Druck-Restriktion r_p = R_p^T * r -> 1 skalarer AMG-V-Zyklus auf A_pp^{CPR} * dp = r_p
//    Stufe 2: Defekt-Update r_corr = r - J * (P_p * dp) via Enzyme Forward-AD -> 1 zelllokaler GPU Block-Jacobi/BILU(0)-Sweep:
inline void apply_cpr_preconditioner(
    size_t N_cells, int M_dofs, const double* r_full, double* z_out,
    double* r_p_buf, double* dp_buf, double* J_Pp_dp_buf)
{
    restrict_quasi_impes_pressure(N_cells, M_dofs, r_full, r_p_buf);    // r_p = R_p^T * r
    amg_pressure_cpr.v_cycle(r_p_buf, dp_buf);                          // dp  = (A_pp^{CPR})^{-1} * r_p (1 skalarer AMG-V-Zyklus!)
    prolongate_and_jvp_enzyme(N_cells, M_dofs, dp_buf, J_Pp_dp_buf);    // J * (P_p * dp) matrixfrei via __enzyme_fwddiff
    apply_cell_block_jacobi_or_bilu0(N_cells, M_dofs, r_full, J_Pp_dp_buf, dp_buf, z_out); // z = M_BILU^{-1}(r - J*P_p*dp) + P_p*dp
}
```

---

### Snippet 31: GPU `ISAI(0)` / Newton-GMRES(6) Dreieckslöser-Ersatz & Transzendentalfreier `ECKEP + HES` Kompressibler Fluss mit Isotherm-Guard (aus [`GPU_Preconditioner_ISAI_2611.00552v2.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/GPU_Preconditioner_ISAI_2611.00552v2.pdf) & [`FVM_KEP_EntropyStable_2505.13374v1.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/FVM_KEP_EntropyStable_2505.13374v1.pdf))
* **Warum wichtig:**
  1. **Eliminiert den sequenziellen Level-Set-Flaschenhals von `cuSPARSE`/`hipSPARSE` SpTRSV (`Dargaville & Pain 2026`):** `ISAI(0)` löst pro Zeile $j$ unabhängig ein winziges dichtes Dreieckssystem $\mathbf{M}(j,\mathcal{J})\mathbf{T}(\mathcal{J},\mathcal{J}) = \mathbf{I}(j,\mathcal{J})$ im Setup und ersetzt Vorwärts-/Rückwärtseinsetzen durch 1–2 reine SpMVs ($2.6\times\text{–}6.8\times$ schneller auf GPUs); alternativ benötigt das Newton-Basis-Polynom $q_6(\mathbf{T})$ **0 Byte Zusatzspeicher und 0 Skalarprodukte**.
  2. **`log`/`exp`-freier `ECKEP`-Fluss (`Bahuguna et al. 2025`) + Isothermer Scherschicht-Guard:** Erhält gleichzeitig kinetische Energie (KEP) und mathematische Entropie rein über arithmetische Mittelwerte + skalare Energiekorrektur $\alpha_3$, mit glatter Überblendung auf `EC1` für $\Delta T \to 0$:
```cpp
// 1. Transzendentalfreier 3D ECKEP Zweipunkt-Fluss (Bahuguna et al. 2025, Gl. 30-31) + Isotherm-Shear-Guard:
inline Flux5 eckep_flux_3d(const Prim5& L, const Prim5& R, const Vec3& n_hat, double gamma) noexcept {
    const double sL = std::log(L.p / std::pow(L.rho, gamma)), sR = std::log(R.p / std::pow(R.rho, gamma)); // im Zell-Loop vorberechnet!
    const double V1_d = ((gamma - sR)/(gamma - 1.0) - 0.5*R.rho*norm2(R.u)/R.p)
                      - ((gamma - sL)/(gamma - 1.0) - 0.5*L.rho*norm2(L.u)/L.p);
    const Vec3   Vm_d = (R.rho / R.p) * R.u - (L.rho / L.p) * L.u;
    const double VE_d = (-R.rho / R.p) - (-L.rho / L.p); // V_E = -rho/p = -1/(R_gas * T)

    const double unL = dot(L.u, n_hat), unR = dot(R.u, n_hat);
    const double F_mass = 0.5 * (L.rho * unL + R.rho * unR);
    const Vec3   u_avg  = 0.5 * (L.u + R.u);
    const double p_avg  = 0.5 * (L.p + R.p);
    const Vec3   F_mom  = F_mass * u_avg + p_avg * n_hat;
    const double FE_avg = 0.5 * ((L.E + L.p) * unL + (R.E + R.p) * unR);
    const double d_psi  = R.rho * unR - L.rho * unL; // Entropiepotential-Sprung

    const double mismatch = F_mass * V1_d + dot(F_mom, Vm_d) + FE_avg * VE_d - d_psi;
    const double dV_norm2 = V1_d*V1_d + norm2(Vm_d) + VE_d*VE_d + 1e-30;
    // Kritischer numerischer Guard: Bei isothermer Scherschicht (VE_d -> 0, Vm_d != 0) glatt auf EC1 blenden!
    if (VE_d * VE_d >= 1e-12 * dV_norm2) {
        const double half_alpha3 = mismatch / (VE_d * VE_d + 1e-30);
        return {F_mass, F_mom, FE_avg - half_alpha3 * VE_d};
    } else {
        const double half_alpha1 = mismatch / dV_norm2;
        return {F_mass - half_alpha1 * V1_d, F_mom - half_alpha1 * Vm_d, FE_avg - half_alpha1 * VE_d};
    }
}
```

---

### Snippet 32: Nicht-Intrusiver Source-Separated Harmonic-Balance-Operator $E_{nm}$ & Reelles $2\times 2$ Zweiphasen-Helmholtz-PML-System (aus [`Solver_HarmonicBalance_2605.03479v2.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/Solver_HarmonicBalance_2605.03479v2.pdf) & [`Acoustics_HelmholtzPML_2610.14057v1.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/Acoustics_HelmholtzPML_2610.14057v1.pdf))
* **Warum wichtig:**
  1. **Source-Separated Harmonic Balance (`Zhu, Wu, Wei & Kun Xu 2026`, Gl. 19, 35, 39):** Macht jeden bestehenden stationären FVM-Löser ohne Änderung der Face-Flux-Kerne zu einem $8\times\text{–}14\times$ schnelleren Periodik-Löser über $N_T = 2N_H + 1$ Zeit-Instanzen durch Addition der reellen schiefsymmetrischen Kopplungsquelle $\omega V_i \sum_m E_{nm}\mathbf{W}_{i,m}$ und lokaler Pseudo-Zeitschritt-Dämpfung $+\omega N_H$.
  2. **Kartesische Helmholtz-PML & PLIC-Dichtemittelung (`Xu, Liu, Bothe & Maric 2026`, Gl. 6–15):** Exakte reelle $2\times 2$-Blockkoeffizienten $(C_0, C_1, \mathbf{T}_0, \mathbf{T}_1)$ unter $e^{-i\omega t}$-Konvention ($\sigma_i \le 0$):
```cpp
// 1. Reelle schiefsymmetrische Time-Spectral Differenziermatrix E_{nm} (N_T = 2*N_H + 1, Zhu & Xu 2026, Gl. 19 & 39):
inline double harmonic_balance_E(int n, int m, int N_H) noexcept {
    if (n == m) return 0.0;
    const int N_T = 2 * N_H + 1;
    const double sign = ((std::abs(n - m) & 1) != 0) ? -0.5 : 0.5;
    return sign / std::sin(3.14159265358979323846 * double(n - m) / double(N_T));
}
inline double hb_local_pseudo_dt(double cfl, double nu_conv_cell, double omega, int N_H) noexcept {
    return cfl / (nu_conv_cell + omega * double(N_H)); // Spektralradius rho(omega * E) == omega * N_H!
}

// 2. Kartesische PML-Tensoren (T0, T1) & Reaktionskoeffizienten (C0, C1) für e^{-i*omega*t} mit sigma_x,y,z <= 0 (Gl. 7-8):
struct HelmholtzPmlCoeffs { double C0, C1; double T0[3], T1[3]; };
inline HelmholtzPmlCoeffs compute_helmholtz_pml(double rho, double beta, double omega, const double sig[3]) noexcept {
    HelmholtzPmlCoeffs c{}; // WICHTIG: sig[i] <= 0 innerhalb der PML für auslaufende Wellendämpfung unter e^{-i*omega*t}!
    c.C0 = rho * beta * (sig[0]*sig[1] + sig[0]*sig[2] + sig[1]*sig[2]);
    c.C1 = rho * beta * (omega * (sig[0] + sig[1] + sig[2]) - (sig[0]*sig[1]*sig[2]) / omega);
    for (int i = 0; i < 3; ++i) {
        const int j = (i + 1) % 3, l = (i + 2) % 3;
        const double denom = omega * omega + sig[i] * sig[i];
        c.T0[i] = (sig[i] * (sig[j] + sig[l] - sig[i]) - sig[j] * sig[l]) / denom;
        c.T1[i] = ((sig[0]*sig[1]*sig[2]) / omega + omega * (sig[j] + sig[l] - sig[i])) / denom;
    }
    return c;
}
```

---

### Snippet 33: Positivitätsgarantiertes RANS-Turbulenz-Warm-Start-Decoding & `GLOBE` $E(3)$-Äquivarianter Barnes-Hut-Monopolkern (aus [`AI_WarmStart_TransolverRANS_2611.01240v1.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/AI_WarmStart_TransolverRANS_2611.01240v1.pdf) & [`AI_Surrogate_GLOBE_2511.15856v4.pdf`](file:///G:/Datein/Projects/CFDSolver/resources/papers/AI_Surrogate_GLOBE_2511.15856v4.pdf))
* **Warum wichtig:**
  1. **Divergenzfreier KI-RANS-Restart (`Zafar et al. 2026`, Gl. 2, A.2 & C.1):** Kodiert $(\tilde{\nu}, k, \omega)$ über verschobene Logarithmen $\ell_j = \ln((\chi_j + f_j)/\chi_{0j})$ und erzwingt beim Zurückschreiben in den C++-Solver strikte Positivitäts-Floors ($0/121$ Divergenzen auf NASA CRM bei $2.55\times$ Speedup!).
  2. **Vorzeichenstabile `GLOBE` Barnes-Hut-Cluster-Momente (`Sharpe, NeurIPS 2026`, Gl. 3, 6, 9–10):** Da gelernte Quellstärken $w_s \in \mathbb{R}$ ihr Vorzeichen wechseln ($\sum w_s a_s \approx 0$ möglich!), gewichtet der Cluster-Schwerpunkt $\bar{\mathbf{x}}_{C_S}$ ausschließlich mit den strikt positiven Dreiecksflächen $a_s > 0$:
```cpp
// 1. Positivitätsgarantiertes Shifted-Log Encoding/Decoding für SA & k-omega SST Warm-Starts (Zafar et al. 2026, Gl. A.2 & C.1):
inline double encode_turb_var(double chi, double chi0, double f_off) noexcept {
    return std::log((std::max(chi, 0.0) + f_off) / chi0); // f_off = {1e-9 (nuTilda), 1e-6 (k), 1.0 (omega)}
}
inline double decode_turb_var(double ell_pred, double s_t, double ell_inf, double chi0, double f_off, double chi_min) noexcept {
    const double ell = ell_inf + s_t * ell_pred;
    return std::max(chi0 * std::exp(ell) - f_off, chi_min); // Garantiert > 0 beim Solver-Start!
}

// 2. GLOBE C^inf smoothlog, Lamb-Oseen 3D-Fernfeld-Envelope & flächengewichtetes Barnes-Hut-Cluster (Sharpe 2026, Gl. 3, 6, 9-10):
inline double globe_smoothlog(double x) noexcept { return -std::expm1(-x) * std::log1p(x); } // ~ x^2 (x->0), ~ ln(x) (x->inf)
inline double globe_lamb_oseen_3d(double r2) noexcept { return -std::expm1(-r2) / (r2 + 1.0); } // -> 0 bei r=0, ~ 1/r^2 für r->inf
inline bool globe_bh_accept(double diag_T, double diag_S, double min_sep_r2, double theta_bh) noexcept {
    const double d = diag_T + diag_S;
    return (d * d) < (theta_bh * theta_bh * min_sep_r2); // theta_bh = 0 reproduziert exakte dichte E(3)-Summe!
}
```

---

### Snippet 34: GCL-Exakte `fvDOM` Overhang-Pixelation, Doppelt-Stochastische Sinkhorn-Knopp 3D-Householder-Spiegelmatrix & Symmetrischer S2S-Closure (aus [`Radiation2Gemini4HydrogenHigh/include/radiation_fvdom.hpp#L662-L759`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Radiation2Gemini4HydrogenHigh/include/radiation_fvdom.hpp#L662-L759) & [`radiation_wsggm_s2s.hpp#L605-L694`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Radiation2Gemini4HydrogenHigh/include/radiation_wsggm_s2s.hpp#L605-L694))
* **Warum wichtig:**
  1. **GCL-erhaltende Control-Angle-Overhang-Zerlegung (`radiation_fvdom.hpp:662-669`):** Auf schrägen Polyeder-/Cut-Cell-Wänden spaltet Sub-Pixel-Integration $F_l = w_l(\boldsymbol{\Omega}_l\cdot\mathbf{n}_f)$ in $D_{\text{out}}[l] \ge 0$ und $D_{\text{in}}[l] \le 0$ unter strikter Erhaltung von $D_{\text{out}}[l] + D_{\text{in}}[l] \equiv F_l$ — das garantiert gleichzeitig **Diagonalpositivität** und **exakte Erhaltung homogener Strahlungsfelder**.
  2. **Sinkhorn-Knopp für gekrümmte 3D-Spiegel (`fvDOM`) & S2S-Sichtfaktoren (`radiation_wsggm_s2s.hpp:668-694`):** Normiert die 3D-Householder-Reflexionsmatrix gleichzeitig auf Zeilensumme $-D_{\text{in}}[l]$ und Spaltensumme $D_{\text{out}}[m]$ ($5.7\times 10^{-15}$ Spiegelfehler!) bzw. skaliert die S2S-Austauschmatrix symmetrisch $G_{ij} \leftarrow s_i s_j G_{ij}$ ($A_i F_{ij} = A_j F_{ji}$ auf $1.99\times 10^{-17}$ bei $\sum_j F_{ij} = 1$ auf $1.09\times 10^{-14}$!):
```cpp
// 1. GCL-exakte Overhang-Aufspaltung D_out >= 0, D_in <= 0 mit D_out + D_in == Fl (radiation_fvdom.hpp:663-669):
const double Fl = d.weight * dot(d.dir, ba.normal);
if (Fl >= 0.0) {
    ba.D_in[l]  = std::min(0.0, raw_in);
    ba.D_out[l] = Fl - ba.D_in[l];
} else {
    ba.D_out[l] = std::max(0.0, raw_out);
    ba.D_in[l]  = Fl - ba.D_out[l];
}

// 2. Symmetrisches Sinkhorn-Knopp auf G_ij = A_i * F_ij: erzwingt sum_j F_ij == 1 OHNE Reziprozität G_ij == G_ji zu brechen!
for (int it = 0; it < 120; ++it) {
    double max_err = 0.0;
    for (int i = 0; i < M; ++i) {
        double s = 0.0;
        for (int j = 0; j < M; ++j) s += G_exch[i * M + j];
        row_sum[i] = s;
        max_err = std::max(max_err, std::abs(s - area[i]) / std::max(area[i], 1e-30));
        scale[i] = (s > 1e-30) ? std::sqrt(area[i] / s) : 1.0;
    }
    if (max_err < 1e-14) break;
    for (int i = 0; i < M; ++i)
        for (int j = 0; j < M; ++j) G_exch[i * M + j] *= scale[i] * scale[j];
}
```

---

### Snippet 35: Konormale $3\times 3$-SPD-Tensor-Zerlegung $\mathbf{S}_f^* = \mathbf{K}_f\mathbf{S}_f$ & Serien-Kontaktwiderstand $R_{\text{contact}}$ für Anisotropes Multi-Region CHT (aus [`Radiation2Gemini4HydrogenHigh/include/cht_multiregion.hpp#L676-L775`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Radiation2Gemini4HydrogenHigh/include/cht_multiregion.hpp#L676-L775))
* **Warum wichtig:** Eine naive geometrische Zerlegung von $\mathbf{S}_f$ verschluckt auf orthogonalen Gittern alle Nebendiagonal-Terme $K_{xy}, K_{xz}$ (z. B. schräg gewickelte Li-Ionen-Zellen oder Faserverbunde!). Die Zerlegung des **Konormalenvektors** $\mathbf{S}_f^* = \mathbf{K}_f \mathbf{S}_f = D^*\mathbf{d}_{PN} + \mathbf{T}_f^*$ mit harmonischer Tensor-Inversenmittelung $\mathbf{K}_f = (w_P\mathbf{K}_P^{-1} + w_N\mathbf{K}_N^{-1})^{-1}$ ist dagegen auf orthogonalen wie verzerrten Gittern 100 % konsistent und bindet $R_{\text{contact}}\;[\text{m}^2\text{K/W}]$ exakt in Reihe ein:
```cpp
// 1. Harmonisches 3x3-Tensormittel & Konormalen-Zerlegung auf Innenflächen (cht_multiregion.hpp:676-694):
const Mat3 Kf       = invert_mat3(invert_mat3(K_cell[P]) * wP + invert_mat3(K_cell[N]) * wN);
const Vec3 Sf_star  = Kf.mul(Sf); // Konormalenvektor K_f * S_f!
const double D_star = std::max(dot(Sf_star, dPN) / d2, 0.05 * (norm(Sf_star) / std::sqrt(d2)));
const Vec3 Tf_star  = Sf_star - D_star * dPN; // Enthält sowohl Gitter-Schiefe als auch Tensor-Anisotropie K_{xy}!
const double deferred_rhs = -dot(wP * grad_T[P] + wN * grad_T[N], Tf_star);

// 2. Exakter Serien-Wärmedurchgang mit Kontaktwiderstand R_contact [m^2 K/W] am CHT-Interface (cht_multiregion.hpp:758-775):
const Vec3 SA_star = K_cell[A].mul(A_ov * nA), SB_star = K_cell[B].mul(-A_ov * nA);
const double DA    = std::max(dot(SA_star, dAf) / dA2, 0.05 * (norm(SA_star) / std::sqrt(dA2)));
const double DB    = std::max(dot(SB_star, dBf) / dB2, 0.05 * (norm(SB_star) / std::sqrt(dB2)));
const double U_AB  = 1.0 / ((R_contact / std::max(A_ov, 1e-30)) + (1.0 / DA) + (1.0 / DB));
const double corr_AB = dot(grad_T[A], SA_star - DA * dAf) / DA - dot(grad_T[B], SB_star - DB * dBf) / DB;
```

---

### Snippet 36: $1/\rho$-Symmetrisiertes `BSR2` Helmholtz-PML, $e^{-i\omega t}$-Konsistenter `CSL`-Shift $(1+i\beta_{\text{csl}})k_\alpha^2$ & Exaktes Gor'kov-Potential (aus [`Helmholtz2Knight/.../acoustics_helmholtz_pml.hpp#L180-L223`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Helmholtz2Knight/cpp/acoustics_helmholtz_pml.hpp#L180-L223), [`Helmholtz2Seed21ProPreview/.../helmholtz_csl_precond.hpp.ts#L92-L164`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Helmholtz2Seed21ProPreview/src/code/helmholtz_csl_precond.hpp.ts#L92-L164) + Red-Team-Synthese)
* **Warum wichtig:**
  1. **Halber Speicherbedarf durch 2-Double-`BSR2` (`(a, b)` für $\begin{bmatrix}a & b \\ -b & a\end{bmatrix} \leftrightarrow a - ib$):** Jedes komplexe Matrixelement $K_{pq} = \operatorname{Re}(K_{pq}) + i\operatorname{Im}(K_{pq})$ belegt nur **2 `double`** (`a = +Re(K)`, `b = -Im(K)`) statt 4!
  2. **Kritischer $e^{-i\omega t}$-Vorzeichen-Fix für `CSL` + `PML`:** Unter $p(\mathbf{x},t) = \operatorname{Re}(P e^{-i\omega t})$ hat die auslaufende PML Streckung $s_\xi = 1 + i\gamma_\xi$ ($\gamma_\xi = |\sigma_\xi|/\omega \ge 0$), sodass für $K = -\nabla\cdot(\frac{1}{\rho}\mathbf{\Lambda}_{\text{PML}}\nabla) - \frac{\omega^2}{\rho c^2} J_s$ gilt: $\operatorname{Im}(K) \le 0$. Damit `CSL` und `PML` sich nirgendwo gegenseitig auslöschen ($\operatorname{Im} = 0$ Nullstellen-Falle!), **muss** der Shift unter $e^{-i\omega t}$ lauten: $k^2 \mapsto (1 + i\beta_{\text{csl}})k^2$ mit $\beta_{\text{csl}} \approx 0.5$!
  3. **Exakte Gor'kov-Strahlungskraft $\mathbf{F}_{\text{rad}} = -\nabla U$:** Mit korrektem Dipol-Kontrast $f_2 = \frac{2(\rho_p - \rho_0)}{2\rho_p + \rho_0}$ und Phasor-Zeitmittel $\langle p_1^2\rangle = \frac{1}{2}|P|^2$:
```cpp
// 1. Kompakter 2-Double BSR2-Block für K*P = b als [A, B; -B, A]*[P_re; P_im] = [b_re; b_im]:
struct Bsr2Block { double a = 0.0, b = 0.0; }; // a = +Re(K), b = -Im(K) -> 50% weniger RAM als 2x2 double[4]!
inline void bsr2_apply_add(const Bsr2Block& blk, double x_re, double x_im, double& y_re, double& y_im) noexcept {
    y_re += blk.a * x_re + blk.b * x_im;
    y_im += -blk.b * x_re + blk.a * x_im;
}

// 2. 1/rho-symmetrisierte Helmholtz/CSL-Zelldiagonale unter exp(-i*omega*t) (beta_csl = 0 im Operator, +0.5 im CSL-Precond!):
//    s_i = 1 + i*gamma_i (gamma_i = |sigma_i|/omega >= 0), J_s = s_x * s_y * s_z
inline Bsr2Block helmholtz_csl_mass_term(double rho, double c_snd, double omega,
                                         std::complex<double> J_s, double vol, double beta_csl) noexcept {
    const std::complex<double> shift(1.0, +beta_csl); // WICHTIG: +i*beta_csl unter exp(-i*omega*t), verstaerkt Im(J_s) >= 0!
    const std::complex<double> k_diag = -(omega * omega / (rho * c_snd * c_snd)) * shift * J_s * vol;
    return {k_diag.real(), -k_diag.imag()};
}

// 3. Exaktes zeitgemitteltes 3D Gor'kov-Akustophorese-Potential U(x) aus komplexen Phasoren P & V (F_rad = -grad U):
inline double gorkov_potential_phasor(double a_rad, double rho0, double c0, double rho_p, double c_p,
                                      double P_abs2, double V_abs2) noexcept {
    const double kappa0 = 1.0 / (rho0 * c0 * c0), kappa_p = 1.0 / (rho_p * c_p * c_p);
    const double f1 = 1.0 - kappa_p / kappa0;
    const double f2 = 2.0 * (rho_p - rho0) / (2.0 * rho_p + rho0); // Exakter King/Yosioka-Kawasima Nenner 2*rho_p + rho0!
    const double vol_p = (4.0 / 3.0) * 3.14159265358979323846 * a_rad * a_rad * a_rad;
    return vol_p * (f1 * (P_abs2 / (4.0 * rho0 * c0 * c0)) - f2 * (3.0 * rho0 / 8.0) * V_abs2);
}
```

---

### Snippet 37: Analytische Troe-Falloff-Ableitung, Variabel-$c_p(Y,T)$ Temperatur-Jacobi-Zeile & Magnussen Fine-Structure `EDC`/`PaSR` (aus [`Species1MuseWonderMax/public/code/stiff_chemistry.hpp#L186-L358`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Species1MuseWonderMax/public/code/stiff_chemistry.hpp#L186-L358), [`tci_edc_pasr.hpp#L41-L161`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Species1MuseWonderMax/public/code/tci_edc_pasr.hpp#L41-L161) & [`Species2TencentHy4/.../stiff_chemistry.hpp#L258-L282`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Species2TencentHy4/public/native/include/mrf/stiff_chemistry.hpp#L258-L282))
* **Warum wichtig:** Liefert die exakte geschlossene Kettenregel $\frac{\partial \ln F}{\partial \ln P_r}$ für druckabhängige Troe-Reaktionen (verifiziert auf `< 1e-12` gegen Complex-Step), die exakte Quotientenregel der Temperaturgleichung für konstanten Druck ($c_p, h_k$) und konstantes Volumen ($c_v, u_k$) sowie die nahtlose `PaSR`/`EDC`-Skalierung für turbulente Flammen:
```cpp
// 1. Exakte analytische Troe-Ableitung d(ln F)/d(ln Pr) fuer d(k_eff)/d(c_m) (MuseWonderMax stiff_chemistry.hpp:186-205):
inline double dlnF_dlnPr_troe(double Pr, double Fcent) noexcept {
    if (Pr <= 1e-300 || Fcent <= 1e-300) return 0.0;
    constexpr double ln10 = 2.30258509299404568402;
    const double logF = std::log10(Fcent), logP = std::log10(Pr);
    const double c = -0.4 - 0.67 * logF, n = 0.75 - 1.27 * logF, d = 0.14;
    const double x = logP + c, denom = n - d * x;
    const double u = x / denom, du_dlogP = n / (denom * denom);
    return (logF * (-2.0 * u / ((1.0 + u * u) * (1.0 + u * u))) * du_dlogP); // da d(log10 F)/d(log10 Pr) == d(ln F)/d(ln Pr)!
}

// 2. Exakte Quotientenregel der adiabaten Temperatur-Jacobi-Zeile f_T = -(sum e_k * wdot_k) / (rho * cv_mix) (TencentHy4:258-282):
//    fuer konstantes Volumen (fuer konstanten Druck einfach u_k -> h_k und cv_k -> cp_k ersetzen!):
for (int j = 0; j < N_s; ++j) {
    double sum_e_dw = 0.0;
    for (int i = 0; i < N_s; ++i) sum_e_dw += u_spec[i] * d_wdot_dY[i * N_s + j];
    J_T_Y[j] = -(sum_e_dw + rho * f_T * cv_spec[j]) / (rho * cv_mix);
}
double sum_e_dwT = 0.0, dcv_mix_dT = 0.0;
for (int i = 0; i < N_s; ++i) {
    sum_e_dwT  += cv_spec[i] * wdot[i] + u_spec[i] * d_wdot_dT[i];
    dcv_mix_dT += Y[i] * dcv_spec_dT[i];
}
J_T_T = -(sum_e_dwT + rho * f_T * dcv_mix_dT) / (rho * cv_mix);
```

---

### Snippet 38: Linear Unbedingt Positives Kopecz-Meister `MPRK22(alpha)`, CUDA Warp-Vote Steifheits-Binning (`DLBFoam`) & Positivitätserhaltendes Soret/AFC (aus [`Species2TencentHy4/.../stiff_chemistry.hpp#L530-L597`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Species2TencentHy4/public/native/include/mrf/stiff_chemistry.hpp#L530-L597) & [`src/chemistry.cu#L186-L245`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/Species2TencentHy4/public/native/src/chemistry.cu#L186-L245))
* **Warum wichtig:**
  1. **Lineares M-Matrix `MPRK22` (`Kopecz & Meister 2018`):** Da $P_{ij} = D_{ji} \ge 0$ gilt, ist $\mathbf{M}_{ii} = 1 + \Delta t \sum_j \frac{D_{ij}}{\pi_i} > 0$, $\mathbf{M}_{ij} = -\Delta t \frac{P_{ij}}{\pi_j} \le 0$ eine strikt spaltendiagonaldominante M-Matrix mit $\mathbf{1}^T \mathbf{M} = \mathbf{1}^T$ $\implies$ **1 lineares Gleichungssystem pro Stage garantiert strikt $Y_i^{n+1} > 0$ und $\sum_i Y_i^{n+1} \equiv \sum_i Y_i^n = 1$ auf $10^{-18}$!**
  2. **Warp-aggregiertes CUDA-Binning (`__match_any_sync`):** Gruppiert Zellen ähnlicher chemischer Steifheit ohne globalen Atomic-Stau in homogene GPU-Warps und überspringt kalte Zellen (`bin == 0`) komplett:
```cpp
// 1. Lineare M-Matrix Assemblierung einer MPRK22-Stage mit exakter Spaltensumme == 1 (TencentHy4 stiff_chemistry.hpp:535-548):
for (int i = 0; i < N_s; ++i) {
    double d_sum = 0.0;
    for (int j = 0; j < N_s; ++j) {
        if (i != j) {
            d_sum += D_mat[i][j]; // Zerstoerung von i zugunsten von j (P_{ji} == D_{ij} >= 0)
            M[i * N_s + j] = -dt_stage * P_mat[i][j] / std::max(pi_weight[j], 1e-300);
        }
    }
    M[i * N_s + i] = 1.0 + dt_stage * d_sum / std::max(pi_weight[i], 1e-300); // Spaltensumme sum_i M_{ij} == 1 exakt!
}

// 2. Positivitaetserhaltender Soret-Koeffizient D_{T,k} (verschwindet exakt fuer Y_k -> 0 und Y_k -> 1!):
const double alpha_T_k = -c_soret * Y[k] * (1.0 - Y[k]) * (std::sqrt(M_mean / MW[k]) - 1.0);
const double D_therm_k = rho * D_mix[k] * alpha_T_k;
```

---

### Snippet 39: Überlauffreies 3D-Polyeder-`THINC/QQ` (`logCoshDiffStable`), echtes Multi-Pass-`MULES` & `0.45 %` Quartic-Paraboloid-`CSF` auf `p_rgh` (aus [`VOF1Gemini4CarbonHigh/multiphase_thinc_vof.hpp#L18-L72`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/VOF1Gemini4CarbonHigh/multiphase_thinc_vof.hpp#L18-L72), [`balanced_csf.hpp#L266-L305`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/VOF1Gemini4CarbonHigh/balanced_csf.hpp#L266-L305) & [`VOF2Gemini4Neon/index.html#L2005-L2040`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/VOF2Gemini4Neon/index.html#L2005-L2040))
* **Warum wichtig:** Kombiniert die drei stärksten Bausteine für Phase 3E: (1) exakte, überlauffreie Swept-Prism-`THINC/QQ`-Integration (für beide Vorzeichen von `ds` exakt), (2) die 7-Term-Quartic-Paraboloid-Height-Function (`+ r^4`-Term absorbiert Kugel-Overhang $\mathcal{O}(r^4/R^3)$ $\implies$ `0.45 %` Laplace-Fehler auf verzerrten 3D-Polyedern bei $\rho_l/\rho_g=1000$!) und (3) das echte iterative Multi-Pass-`MULES` mit abnehmendem Restfluss `lambda_f *= (1 - frac)`:
```cpp
// 1. Ueberlauffreies ln(cosh(a)) - ln(cosh(b)) & Swept-Prism THINC/QQ (VOF1Gemini4CarbonHigh:18-72):
MP_HD double logCoshDiffStable(double a, double b) {
    const double aa = std::abs(a), ab = std::abs(b);
    return (aa - ab) + std::log1p(std::exp(-2.0 * aa)) - std::log1p(std::exp(-2.0 * ab));
}
// P = zeta + 0.5*(cxx*xi^2 + 2*cxy*xi*eta + cyy*eta^2), ds = -(un*dtSub/h_d) * dot(nOut, n_donor):
const double a = beta * (P + dOffset), b = beta * (P + ds + dOffset);
const double alpha_swept = std::clamp(0.5 + 0.5 * logCoshDiffStable(a, b) / (beta * (-ds)), 0.0, 1.0);

// 2. 7-Term Quartic-Paraboloid Height-Function auf Polyeder-Sub-Tet-Ankern (VOF1Gemini4CarbonHigh balanced_csf.hpp:283-305):
const double row[7] = {1.0, x, y, x * x, x * y, y * y, r2 * r2}; // r2^2 absorbiert O(r^4/R^3)-Bias!
// Nach Loesung von (A^T W A) coeff = A^T W z:
const double ax = coeff[1], ay = coeff[2], bxx = 2.0 * coeff[3] / hRef, bxy = coeff[4] / hRef, byy = 2.0 * coeff[5] / hRef;
kappaCell[i] = ((1.0 + ay * ay) * bxx - 2.0 * ax * ay * bxy + (1.0 + ax * ax) * byy)
             / std::pow(1.0 + ax * ax + ay * ay, 1.5);

// 3. Echtes iteratives Multi-Pass-MULES (VOF2Gemini4Neon index.html:2005-2040 — mit Restfluss lambda_f!):
alpha = alpha_low;
for (int pass = 0; pass < mules_iters; ++pass) {
    // p_plus/p_minus aus rem = lambda_f[f] * anti_flux[f], q_plus = (1 - alpha[c]) * V[c], q_minus = alpha[c] * V[c]
    for (size_t f = 0; f < ni; ++f) {
        const double rem = lambda_f[f] * anti_flux[f];
        if (rem == 0.0) continue;
        const double frac = (rem > 0.0) ? std::min(r_minus[o], r_plus[n]) : std::min(r_plus[o], r_minus[n]);
        const double dvol = dts * frac * rem;
        alpha[o] -= dvol / V[o]; alpha[n] += dvol / V[n];
        lambda_f[f] *= (1.0 - frac); // Nur der ungenutzte Restfluss geht in den naechsten Pass!
    }
}
```

---

### Snippet 40: Massenexakte Patankar-Kavitations-Druck-VOF-Kopplung (`assemble`/`finalize`), $C^1$-`dm_dot/dp <= 0` & Gefalteter 2D-`faMesh`-Wandfilm (aus [`VOF2Fable52Max/index.html#L1154-L1192`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/VOF2Fable52Max/index.html#L1154-L1192), [`#L1315-L1331`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/VOF2Fable52Max/index.html#L1315-L1331) & [`VOF2Gemini4Neon/index.html#L2954-L2973`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/VOF2Gemini4Neon/index.html#L2954-L2973))
* **Warum wichtig:** Behebt den häufigsten Phasenwechsel-Massenfehler (Inkonsistenz zwischen Druck-Dilatation $\nabla\cdot\mathbf{u} = (\frac{1}{\rho_v}-\frac{1}{\rho_l})\dot{m}$ und konservativer $\alpha$-Quelle $-\dot{m}/\rho_l$ $\implies$ `5.76e-16` 4-Phasen-Bilanz im Venturi!), liefert die FD-verifizierte $C^1$-Ableitung $\partial\dot{m}/\partial p \le 0$ und transportiert Film-Impuls exakt um geknickte 3D-Wandkanten:
```cpp
// 1. Exakte 2-Stufen Patankar-Druck-VOF-Kopplung (VOF2Fable52Max index.html:1168-1189):
const double dv = 1.0 / pp.rho_v - 1.0 / pp.rho_l;
const double cc = (1.0 - a) / pp.rho_l + a / pp.rho_v;               // (1-a)/rho_l + a/rho_v (Transport + Dilatation)
const double den = 1.0 + dt * cc * (mt.Kv + mt.Kc);                  // Patankar-Nenner >= 1
const double da  = (a + dt * cc * mt.Kc) / den - a;                  // garantiert a + da in [0, 1] fuer jedes dt > 0!
const double relax = std::fabs(da) > maxAlphaChange ? maxAlphaChange / std::fabs(da) : 1.0;
mdot0[c]  = -relax * da / (dt * cc);                                 // Effektive Patankar-Rate [kg/(m^3.s)]
dmdp[c]   =  relax * mt.dmdot_dp(a) / den;                           // <= 0 -> M-Matrix-Diagonale!
volSrc[c] =  V[c] * dv * mdot0[c];                                   // -> Druck-Poisson RHS
diagP[c]  = -V[c] * dv * dmdp[c];                                    // >= 0 -> Druck-Poisson Diagonale!
// Nach dem Druck-Solve (exakt dieselbe finalisierte Rate mdot fuer VOF & Energie verwenden!):
mdot[c]     = mdot0[c] + dmdp[c] * (pNew[c] - pOld[c]);
alphaSrc[c] = -mdot[c] / pp.rho_l;                                   // -> Konservative alpha-Gleichung!

// 2. C^1-glatte Rayleigh-Plesset-Wurzel + exakte Ableitung (VOF2Gemini4Neon:2955-2962, FD-Err < 1e-8):
const double r = std::sqrt(dp * dp + eps * eps), sq_r = std::sqrt(r);
const double sq = dp / sq_r;                                         // == 0 bei dp=0, ~ sqrt(dp) fuer dp >> eps
const double dsq = (0.5 * dp * dp + eps * eps) / (r * r * sq_r);     // exakte Ableitung d(sq)/d(dp) > 0!

// 3. Impulstransport im 2D-faMesh-Wandfilm ueber geknickte 3D-Kanten (VOF2Fable52Max:1324-1329):
const double along = dot(uu, mUp);
const Vec3 ut = uu - mUp * along - mDn * along;                      // Dreht Impuls exakt in Nachbar-Tangentialebene!
```

---

### Snippet 41: 3D Cell-Centered Solid-FVM (Total-Lagrangian Neo-Hookean PK1, Householder-Symmetrie & Solid-Rhie-Chow) + Fattal-Kupferman SPD Log-Conformation $\boldsymbol{\Psi}=\ln\mathbf{B}$ (aus [`PHFVMFSI2Gemini4NeonHigh/solid_fvm.hpp#L56-L85`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/PHFVMFSI2Gemini4NeonHigh/solid_fvm.hpp#L56-L85), [`#L583-L619`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/PHFVMFSI2Gemini4NeonHigh/solid_fvm.hpp#L583-L619) & [`fsi_monolithic_eulerian.hpp#L29-L79`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/PHFVMFSI2Gemini4NeonHigh/fsi_monolithic_eulerian.hpp#L29-L79))
* **Warum wichtig:** Vereint die drei tragenden Säulen für Phase-3F Strukturmechanik & Monolithische Euler'sche FSI — alles `FSI_HD`-dual-target und atomikfrei: (1) kompressible Simo-Pister/Bonet-Wood Neo-Hookean PK1-Spannung inkl. Solid-Rhie-Chow-Stabilisierung und Demirdžić-Cardiff Householder-Spiegelung (`4.38e-16` tangentiale Traktion), (2) garantiert SPD-erhaltende Log-Conformation-Quelle $\dot{\boldsymbol{\Psi}} = \boldsymbol{\Omega}\boldsymbol{\Psi} - \boldsymbol{\Psi}\boldsymbol{\Omega} + 2\mathbf{B}_{\text{sym}}$ mit exaktem Grenzwert für degenerierte Eigenwerte (inkl. $\mathbf{B}=\mathbf{I}$):
```cpp
// 1. Total-Lagrangian Neo-Hookean PK1 + Solid-Rhie-Chow + Householder-Symmetrie (solid_fvm.hpp:66-73, 593-608):
const double J = std::max(F.det(), 1e-12);
const Mat3 FinvT = F.inv_transpose();
const Mat3 PK1 = mu * (F - FinvT) + (lam * std::log(J)) * FinvT;        // P(F) = mu(F - F^-T) + lam*ln(J)*F^-T
// Auf internen Faces: ftrac = P_f*n_0f + alpha_rc * K_f * ((u_N - u_P)/|d| - grad_f * d_hat)
// Auf Householder-Symmetrie-Faces (Demirdzic & Cardiff 2022): R = I - 2 n(x)n
const Mat3 R = householder_reflection(f.normal);
const Mat3 P_f = 0.5 * (pk1[P] + R * pk1[P] * R);
const Vec3 t_sym = f.normal * dot(P_f * f.normal, f.normal);            // exakt 0 Tangentialtraktion!

// 2. Exakte Fattal-Kupferman Log-Conformation-Quelle fuer ALLE Eigenwerte (fsi_monolithic_eulerian.hpp:38-78):
const Mat3 Lt = Qt * L * Q;                                             // L = grad(u) in Eigenbasis von Psi = ln(B)
for (int i = 0; i < 3; ++i) {
    B_sym(i, i) = Lt(i, i);
    for (int j = i + 1; j < 3; ++j) {
        const double denom = lam[j] - lam[i], scale = std::max(lam[i], lam[j]);
        if (std::fabs(denom) > 1e-11 * scale) {
            const double om = (lam[j] * Lt(i, j) + lam[i] * Lt(j, i)) / denom;
            Omega(i, j) = om; Omega(j, i) = -om; B_sym(i, j) = B_sym(j, i) = 0.0;
        } else {                                                        // Exakter Limes bei lam_i == lam_j (z.B. B = I)!
            Omega(i, j) = 0.5 * (Lt(i, j) - Lt(j, i)); Omega(j, i) = -Omega(i, j);
            B_sym(i, j) = B_sym(j, i) = 0.5 * (Lt(i, j) + Lt(j, i));
        }
    }
}
// R_tilde_ij = Omega_ij * (s_j - s_i) + 2*B_sym_ij  ->  dPsi/Dt = (Q * R_tilde * Q^T).sym(), B = exp(Psi) > 0!
```

---

### Snippet 42: Partitioniertes `IQN-ILS` (Twice-MGS Thin-QR + `q_reuse`), Dual-Konservativer RBF-Transfer ($\mathbf{F}_s=\mathbf{H}^T\mathbf{F}_f$), Exakte Simpson-BDF2-DGCL & 4×4-Rodrigues-AMI / Skew-Symmetrische HB-Matrix (aus [`PHFVMFSI2Gemini4NeonHigh/fsi_partitioned_ale.hpp#L77-L265`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/PHFVMFSI2Gemini4NeonHigh/fsi_partitioned_ale.hpp#L77-L265), [`#L489-L551`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/PHFVMFSI2Gemini4NeonHigh/fsi_partitioned_ale.hpp#L489-L551) & [`turbomachinery_hb_ami.hpp#L52-L127`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/PHFVMFSI2Gemini4NeonHigh/turbomachinery_hb_ami.hpp#L52-L127))
* **Warum wichtig:** Behebt Added-Mass-Divergenz bei $\rho_f/\rho_s \ge 2$ (`4.5` Iter/Step statt Divergenz oder 44 Aitken-Iters), garantiert maschinengenaue Kraft-/Arbeits- & BDF2-DGCL-Erhaltung (`7.66e-17 m³/s`) bei 25-%-3D-Mesh-Morphing und liefert den nicht-intrusiven Harmonic-Balance-Operator $\mathbf{E}^T=-\mathbf{E}$ + $4\times 4$-Rodrigues-AMI:
```cpp
// 1. IQN-ILS Update mit Twice-MGS Thin-QR + Spaltenfilter (fsi_partitioned_ale.hpp:253-264):
// V_all = [delta r_k, ..., reused q_reuse], W_all = [delta x_tilde_k, ...] (neueste Spalten zuerst!)
std::vector<double> neg_r(N);
for (size_t i = 0; i < N; ++i) neg_r[i] = -r_k[i];
const auto c = linalg::thin_qr_least_squares(V_all, neg_r, qr_tol);     // min_c ||V_all * c + r_k||_2
for (size_t i = 0; i < N; ++i) x_next[i] = x_tilde_k[i];
for (size_t j = 0; j < W_all.size(); ++j)
    if (c[j] != 0.0) for (size_t i = 0; i < N; ++i) x_next[i] += c[j] * W_all[j][i];

// 2. Exaktes 3D-Dreiecks-Swept-Volume per 3-Punkt-Simpson (algebraisch exakt fuer lineare Knotenbahn! L489-505):
auto integrand = [&](const Vec3& a, const Vec3& b, const Vec3& c) {
    return (dot(da, cross(b, c)) + dot(db, cross(c, a)) + dot(dc, cross(a, b))) / 6.0;
};
const double dV_tri = (integrand(a0, b0, c0) + 4.0 * integrand(am, bm, cm) + integrand(a1, b1, c1)) / 6.0;
// BDF2-DGCL Face-Volumenstrom: Vdot_f^{BDF2} = (3 * dV_curr[f] - dV_prev[f]) / (2 * dt)  ->  7.66e-17 Closure!

// 3. Reell-schiefsymmetrische Source-Separated HB-Differenziermatrix (turbomachinery_hb_ami.hpp:118-126):
// N_T = 2*N_H + 1; U^T E U == 0 exakt (1.08e-19); rein auf Zell-Residuum R_hb += V_c * sum_m E_{nm} U_{m,c}
for (int k = 1; k <= N_H; ++k)
    s += double(k) * std::sin(2.0 * PI * k * (m - n) / double(N_T));
E[n * N_T + m] = (2.0 * omega / double(N_T)) * s;
```

---

### Snippet 43: Atomikfreies `CellFaceCSR`-Reverse-Mode-Adjoint inkl. exakter Rhie-Chow-Ableitung $\partial D_f/\partial\gamma$ (`FaceBarOut`), Holomorphes Complex-Step-GMRES & Binomial-Revolve (aus [`ShapeOptimization1Gemini4HydrogenHigh/discrete_adjoint_ift.hpp#L721-L868`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Optimization/ShapeOptimization1Gemini4HydrogenHigh/discrete_adjoint_ift.hpp#L721-L868), [`#L1052-L1114`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Optimization/ShapeOptimization1Gemini4HydrogenHigh/discrete_adjoint_ift.hpp#L1052-L1114) & [`ShapeOptimization2Fable52Max/cpp/discrete_adjoint_ift.hpp#L437-L508`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Optimization/ShapeOptimization2Fable52Max/cpp/discrete_adjoint_ift.hpp#L437-L508))
* **Warum wichtig:** Schließt die größte Fehlerquelle bei diskreten FVM-Topologie-Adjoints (`frozen-D` verursacht `4–9 %` Gradientenfehler!), arbeitet 100 % atomikfrei über Per-Face-Output-Slots (`FaceBarOut`) + `CellFaceCSR`-Gather (`1.98e-15` gegen Complex-Step `h=1e-30`) und kombiniert sich direkt mit dem exakten Binomial-Revolve-Zeitplan (`0.00e+00` vs. Full-Tape):
```cpp
// 1. Exakter Reverse-Pass fuer harmonisches Rhie-Chow D_f = (d0*d1)/(beta*d1 + (1-beta)*d0) (HydrogenHigh:847-864):
const Scalar bD_f   = -bun_rc * brack;                                  // brack = (E/d)*dp + gp_bar.(T_f - S_f)
const Scalar inv_d2 = Scalar(1.0) / (den_D * den_D);
fb.d0 += bD_f * (beta * d1 * d1) * inv_d2;                              // Schreibt NUR in fbar[f] -> 0 Atomics!
fb.d1 += bD_f * (omb  * d0 * d0) * inv_d2;
bbeta -= bD_f * d0 * d1 * (d1 - d0) * inv_d2;                           // Geometrie-Kettenregel dD_f/dbeta_f!

// 2. Zell-Gather ueber CellFaceCSR -> bar_d[c] -> bar_aP[c] -> bar_alpha[c] -> dL/dgamma_c (HydrogenHigh:1053-1112):
const Scalar inv_aP = Scalar(1.0) / aP_c[c];
bar_cell_V[c] += bar_d[c] * inv_aP;
bar_aP[c]      = -bar_d[c] * (d_c[c] * inv_aP);                         // d_c = V_c / a_{P,c}
bar_alpha[c]  += bar_aP[c] * mesh.cell_volume[c];                       // a_{P,c} enthaelt + alpha(gamma_c) * V_c!
out.bar_gamma[c] = bar_alpha[c] * da_dg + bar_k[c] * dk_dg + bar_qv[c] * dqv_dg;

// 3. Reeller + Komplex-gestoerter Tangent-on-Adjoint-Solve (Fable52Max:443-451, nur 1 Faktorisierung!):
// Realteil:  (dR/dU)^T psi_r = -(dL/dU)_r
// Imag-Teil: (dR/dU)^T psi_i = -(dL/dU)_i - Im((dR/dU)^T) * psi_r   -> exakt selbe ILU0-Faktorisierung wiederverwenden!
```

---

### Snippet 44: Svanberg (2002) Primal-Dual Interior-Point `MMA`, Farin $C^0/G^1/C^2$-NURBS-Nullraumprojektor & Exakter FOSM-Mixed-HVP via Complex-Step Tangent-on-Adjoint (aus [`ShapeOptimization2Fable52Max/cpp/nurbs_shape_adjoint.hpp#L262-L281`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Optimization/ShapeOptimization2Fable52Max/cpp/nurbs_shape_adjoint.hpp#L262-L281), [`cpp/fosm_robust_opt.hpp#L38-L62`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Optimization/ShapeOptimization2Fable52Max/cpp/fosm_robust_opt.hpp#L38-L62) & [`cpp/simp_mma_topopt.hpp#L253-L288`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Optimization/ShapeOptimization2Fable52Max/cpp/simp_mma_topopt.hpp#L253-L288))
* **Warum wichtig:** Liefert die drei fehlenden Phase-4-End-to-End-Optimierungsbausteine in kompaktester, maschinengenau verifizierter Form: (1) exakter FOSM-Designgradient $\nabla_{\boldsymbol{\theta}}(\mu_g + \kappa\sigma_g)$ über nur **1** komplex-gestörten Adjoint-Solve (`2.49e-13` gegen CS, unabhängig von $N_\theta$ und $N_\xi$!), (2) Farin $C^0/G^1/C^2$-Kontinuitätsprojektor für Multi-Patch-STEP-NURBS (`6.11e-16` / `1.55e-15`) und (3) Svanbergs $(m+1)\times(m+1)$-Schur-Komplement im `MMA`-Subproblem (bewährt bei 2 gleichzeitig aktiven Constraints mit `M_nd = 1.13 %`):
```cpp
// 1. Exakter FOSM-Mixed-HVP in EINEM Adjoint-Solve ohne Finite Differenzen (Fable52Max fosm_robust_opt.hpp:42-60):
model.adjoint(theta, muXi, r.mu, r.gradMu, r.dgdxi);                    // s = grad_xi g
// w = Sigma * s,  sigma = sqrt(s^T * w),  Phi = mu + kappa * sigma
for (size_t i = 0; i < nt; ++i) thc[i] = cplx(theta[i], 0.0);
for (size_t i = 0; i < nx; ++i) xic[i] = cplx(muXi[i], kHcs * w[i]);    // kHcs = 1e-30 entlang Sigma * s!
model.adjoint_cs(thc, xic, g, dth, dxi);                                // Forward-over-Reverse Tangent-on-Adjoint!
for (size_t i = 0; i < nt; ++i) {
    r.gradSigma[i] = dth[i].imag() / kHcs / r.sigma;                    // = (1/sigma) * (d^2 g / dtheta dxi) * (Sigma*s)
    r.gradPhi[i]   = r.gradMu[i] + kappa * r.gradSigma[i];
}

// 2. Farin C0 / G1 (order=1) / C2 (order=2) Linearer Multi-Patch-Projektor (Fable52Max nurbs_shape_adjoint.hpp:267-279):
// C0: P^A_{nuA-1, j} - P^B_{0, j} = 0;  G1/C2: d^k S^A/du^k(1,v) - lambda^k * d^k S^B/du^k(0,v) = 0 (MGS-orthonormiert!)
for (int k = 1; k <= order; ++k) {
    std::vector<double> g(3 * ncp, 0.0);
    const double lk = std::pow(lambdaG1, k);
    for (int i = 0; i < pa.nu; ++i) g[3 * (i * nv + j) + c]        +=      bspline_basis(i, pa.p, 1.0, pa.ku, k);
    for (int i = 0; i < pb.nu; ++i) g[3 * (ncpA + i * nv + j) + c] -= lk * bspline_basis(i, pb.p, 0.0, pb.ku, k);
    pr.add_row(g);                                                      // Twice-MGS -> pr.project(dP) erhaelt G1/C2 exakt!
}
```

---

### Snippet 45: FreeMHD Sphärischer DtN-Operator (SPD-Woodbury-Cholesky) & Schiefsymmetrisches SPD-All-Alfvén IMEX-MHD (aus [`MHDPlasmaElectrochemical2Gemini4NeonHigh/mhd_imex_fvm.hpp#L977-L1025`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/MHDPlasmaElectrochemical2Gemini4NeonHigh/mhd_imex_fvm.hpp#L977-L1025) & [`#L1531-L1593`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/MHDPlasmaElectrochemical2Gemini4NeonHigh/mhd_imex_fvm.hpp#L1531-L1593))
* **Warum wichtig:** Ersetzt riesige Vakuum-Farfield-Gitter um Spulen/E-Motoren durch eine exakte sphärische Harmonischen-DtN-Randbedingung (108× genauer als Dirichlet bei gleichem kompakten Radius!) und stabilisiert Alfvén-Wellen bei beliebiger magnetischer Steifheit über einen exakt SPD Crank-Nicolson Schur-Operator (`Ma=1e-3`, `dt = 81.3 × dt_ac`):
```cpp
// 1. FreeMHD Sphärischer DtN-Matvec (SPD Woodbury-Elimination von u_f direkt in PCG, mhd_imex_fvm.hpp:978-995):
// M_{jk} = delta_{jk} * R/(l_j+1) + sum_f (A_f/R^2) * d_f * Y_{fj} * Y_{fk}  (Cholesky-faktorisiert -> solve_M)
for (int i = 0; i < nb; ++i) {
    const double wu = (bnd_area[i] * inv_R2) * u[bnd_cells[i]];
    const double* yi = &Y_mat[size_t(i) * nh];
    for (int j = 0; j < nh; ++j) btu[j] += wu * yi[j];
}
solve_M(btu, g);                                                        // g = M^{-1} B^T u
for (int i = 0; i < nb; ++i) {
    const double* yi = &Y_mat[size_t(i) * nh];
    double s = 0.0;
    for (int j = 0; j < nh; ++j) s += yi[j] * g[j];
    y[bnd_cells[i]] += bnd_area[i] * s;                                 // +R^2 B M^{-1} B^T u (garantiert SPSD!)
}
// 2. Exakter All-Alfven Schur-Komplement (bei div_h(B)=0 ist V*D_B schiefsymmetrisch -> (V D_B)^T V^{-1} (V D_B) SPD!):
// [diag(rho*V/dt) - (theta^2*dt/mu0) * (V D_B) * V^{-1} * (V D_B)] u** = rhs  -> PCG ohne Alfven-CFL-Limit!
```

---

### Snippet 46: Trainingsfreies Analytisches Koopman-Spektral-ROM für Li-Ion-Kugeldiffusion (`tan b = b` + Exakter Rayleigh-Rest `1/5 - 2 ∑ 1/b_m²`) (aus [`MHDPlasmaElectrochemical2Gemini4NeonHigh/battery_koopman_tdfn.hpp#L54-L111`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/MHDPlasmaElectrochemical2Gemini4NeonHigh/battery_koopman_tdfn.hpp#L54-L111))
* **Warum wichtig:** Ersetzt innere 400-CV-Radial-FVM-Gitter pro Zelle in 3D-/P2D-Batteriesimulationen durch `M = 12` trainingsfreie analytische Eigenmoden + exakte quasi-stationäre Rest-Reihe — **`490×` schneller** bei `< 1.54 mV` @ 4C, subnormal-frei und 100 % warp-uniform auf CUDA-GPUs (`em_electrochem_cuda.cuh:206-508`):
```cpp
// Newton-Nullstellen von sin(b) - b*cos(b) = 0 + exakter Rayleigh-Rest r_tail = 1/5 - 2*sum(1/b_m^2) (L60-110):
double sum_inv_b2 = 0.0;
for (int m = 1; m <= M; ++m) {
    const double p = (double(m) + 0.5) * kPi;
    double b = p - 1.0 / p;
    for (int it = 0; it < 16; ++it) {
        const double sb = std::sin(b), cb = std::cos(b);
        const double db = (sb - b * cb) / (b * sb);
        b -= db;
        if (std::fabs(db) < 1e-15 * b) break;
    }
    beta[m - 1] = b; beta2[m - 1] = b * b; sum_inv_b2 += 1.0 / (b * b);
}
r_tail = 0.2 - 2.0 * sum_inv_b2;                                        // Exakter Rest fuer Moden m = M+1..inf!
// Pro Zeitschritt (expm1 verhindert Ausloeschung bei kleinem z = D_s*b_m^2*dt/R_p^2):
// c_surf^{n+1} = c_free - (3*dt/R_p + sum_m g_m + r_tail*R_p/D_s) * j^{n+1}
```

---

### Snippet 47: Bernoulli-Fréchet Log-Conformation $z/(e^z-1)$, Konvexitätsgesichertes Implizites `advanceLog` & `arXiv:2606.04005` Entropie-Budget-Rekonstruktion (aus [`MeltingSolidificationNonNewtonianSolver2GPTAstra63Max/index.html#L1276-L1404`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/MeltingSolidificationNonNewtonianSolver2GPTAstra63Max/index.html#L1276-L1404))
* **Warum wichtig:** Beseitigt High-Weissenberg-Blow-up (`Wi = 25`, `0.00e+00` Entropie-Exzess, während Direkt-`B` in Schritt 1 SPD verliert!) **ohne jedes Eigenwert-Clipping**: glatt bei beliebigen mehrfachen Eigenwerten über die Bernoulli-Funktion $\beta(z) = z/(e^z-1)$ + konvexe Backward-Euler-Energieschranke + exakte Jensen-Entropie-Budget-Limitierung der WLS-Steigung:
```cpp
// 1. Exakte Frechet-Ableitung von ln(B) fuer ALLE (auch degenerierte) Eigenwerte (GPTAstra63Max index.html:1276-1317):
MD_HD inline double bernoulliFactor(double z) {
    if (::fabs(z) < 1.e-4) return 1.0 - 0.5*z + z*z*(1.0/12.0 - z*z/720.0);
    return z / ::expm1(z);
}
// Im Eigenraum von Psi = ln(B) (L = Q^T G Q, gap = eig.d[i] - eig.d[j]):
local(i, j) = local(j, i) = bernoulliFactor(gap) * L(i, j) + bernoulliFactor(-gap) * L(j, i);

// 2. Konvexitaetsgesichertes implizites Log-Update (lehnt unzulaessige Schritte ab statt Clipping! L1342-1353):
// Konvexitaet von F(Psi) => F(Psi1) - F(Psi0) <= dF(Psi1):(Psi1 - Psi0) = dt*(tau1:G - D1)
const double work = dt * inner(next.tau, x.G);
next.ok = next.energy + dt * next.dissipation <= old.energy + work + tol;
// 3. Entropie-Budget-Slope-Limiter (arXiv:2606.04005, L1385-1402): Bisektiert theta in [0,1] sodass
//    sum_q w_q * F(mean.psi + theta * dPsi_q) <= F(mean.psi) + budget!
```

---

### Snippet 48: All-Knudsen AP-`DUGKS` + Exakt 2.-Ordnungs-Eliminierte FSI-Vibroakustik-Kopplung (`Solid-FVM <-> Helmholtz-PML`) (aus [`IcingAndAblation1Gemini4CarbonHigh/vdugks_ablation.hpp#L669-L715`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/IcingAndAblation1Gemini4CarbonHigh/vdugks_ablation.hpp#L669-L715) & [`porous_biot_vibroacoustics.hpp#L995-L1026`](file:///G:/Datein/Projects/CFDSolver/resources/reference_spickzettel/LMArena/Solver/IcingAndAblation1Gemini4CarbonHigh/porous_biot_vibroacoustics.hpp#L995-L1026))
* **Warum wichtig:** Kopplungs-Kern für zwei hochkomplexe Spezialmodule: (1) die exakt asymptotik-erhaltenden Guo-DUGKS-Transformationsgewichte (liefern das Knudsen-Minimum `Q(1.0)=1.5417` auf `0.056 %` ohne Lookups!) und (2) die exakt 2.-Ordnungs-eliminierte monolithische Fluid-Struktur-Interface-Bedingung für `Solid-FVM <-> Helmholtz-PML` (`7.11e-15` Leistungsbilanz & `0.0012 %` Added-Mass-Resonanzverschiebung):
```cpp
// 1. Exakt 2.-Ord.-eliminierte FSI-Interface-Kopplung fuer Solid-FVM <-> Helmholtz-PML (CarbonHigh:995-1026):
//    u_nI = (u_nS - (d_S / Mc) * p_F) / denom,   p_I = (p_F - rho_f * w2 * d_F * u_nS) / denom
//    denom = 1 - rho_f * w2 * d_F * d_S / Mc     (w2 = omega^2, Mc = lambda + 2*mu)
const cdouble inv_d = cdouble(1.0, 0.0) / (cdouble(1.0, 0.0) - (vp.rho_f * w2 * dF * dS) / Mc);
for (int i = 0; i < 3; ++i) {
    tb.add(rs + i, rf, A * ns_vec[i] * inv_d);                                           // Solid: +A * p_I * n_s
    for (int j = 0; j < 3; ++j)
        tb.add(rs + i, rs + j, -A * ns_vec[i] * ns_vec[j] * inv_d * (vp.rho_f * w2 * dF));
}
for (int j = 0; j < 3; ++j) tb.add(rf, rs + j, A * w2 * ns_vec[j] * inv_d);              // Fluid: +A * w2 * u_nI
tb.add(rf, rf, -A * w2 * (dS / Mc) * inv_d);

// 2. Asymptotik-erhaltende DUGKS-Gewichte (Guo et al., h = dt/2, vdugks_ablation.hpp:669-715):
//    c_tp_t = (2*tau - dt)/(2*tau + dt),  c_tp_s = 2*dt/(2*tau + dt)   (Zell-Update f_tilde -> f_tilde^+)
//    c_bp_t = (2*tau - h)/(2*tau + dt),   c_bp_s = 3*h/(2*tau + dt)    (Halbschritt f_bar^+ fuer Face-Rekonstruktion)
//    c_b    = 2*tau/(2*tau + h),          c_s    = h/(2*tau + h)       (Rueckgewinnung f_face aus f_bar_face)
```




