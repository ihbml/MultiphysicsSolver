---
name: Review & Physik/Solver-Feedback
about: Strukturiertes Feedback zu Numerik, Physik-Validierung, Performance oder Architektur
title: "[Review] "
labels: ["review"]
assignees: []
---

## 1. Bereich / Modul
- [ ] Geometry / CAD / Mesher (`backend/geometry/`, `backend/meshing/`)
- [ ] Core Flow & Linearlöser (`backend/solver/native/`)
- [ ] Multiphysik-Module (Phase 3A–3G: Turbulenz, Strahlung/CHT, Chemie, VOF, Solid/FSI, MHD)
- [ ] Optimierung (Phase 4: TopOpt, Formoptimierung, Robust/FOSM, Super-Elements-Bridge)
- [ ] IPC / Telemetrie / I/O (`backend/ipc/`, `backend/native_rust/`)
- [ ] Benchmarks / Validierungsreports (`docs/benchmarks/`)

## 2. Betroffene Datei(en) / Commit / Report
- **Datei / Pfad:** `...`
- **Commit / Report:** `...`

## 3. Testfall / Reproduktion
- **Case / Benchmark:** (z. B. `icoFoam/cavity`, `simpleFoam/pitzDaily`, `hartmann`, eigenes Netz)
- **Parameter / Gittergröße:** (z. B. Zellenanzahl, BCs, Toleranzen)

## 4. Beobachtung (Ist-Zustand)
Beschreibe kurz die gemessenen Werte, Residuen, Abweichungen oder Laufzeiten:
- ...

## 5. Erwartung / Vorschlag (Soll-Zustand)
Was wäre physikalisch/numerisch zu erwarten oder welcher Fix bietet sich an?
- ...

## 6. Priorität / Typ
- [ ] Blocker (blockiert nächste Phase / TopOpt)
- [ ] Physik- / Numerik-Bug
- [ ] Performance-Flaschenhals
- [ ] Test- / Report-Disziplin
- [ ] Nice-to-have / Architektur-Idee
