# Phase 5I Benchmark Report: `GLOBE`, `AdaLN-Transolver`, `CDA`/Resolvent, TopOpt-Konnektivität/Brinkman-SST & Natives NX-`.prt`-Parsing

- **Datum:** 2026-12-18
- **Plattform:** Windows 11 x64, MSVC Release (`/O2 /arch:AVX2 /openmp`), CUDA 12.9 (`sm_61`), Python 3.14.7
- **Build:** `tools/dev.py build` → `[BUILD OK] cfd_mesher_native & cfd_solver_native Release (cuda=ON) built & ABI verified in 13.9s`

## 1. Übersicht der 4 neuen Bausteine

| Baustein | Dateien (< 800 Z.) | Live-Messwerte | Status |
| :--- | :--- | :--- | :---: |
| **`GLOBE` Karras-Morton Barnes-Hut + `AdaLN-Transolver` Warm-Start** | [globe_morton_bh.hpp](../../backend/solver/native/include/globe_morton_bh.hpp), [globe_preview.py](../../backend/solver/globe_preview.py) | 5.120 Dreiecke: `3.98 ms` Build + `10.94 ms` Eval (**`14.92 ms`** gesamt, `< 200 ms`); SO(3)+Translation `< 1e-12`, O(3)-Spiegelung exakt `0`; IPC `geometry.preview_globe`; `ShiftedLogTurbulenceTransform` positivitätsgarantiert auch bei `ell=-50` | **PASS** |
| **`CDA` Sensor-Nudging + Shift-Invert Arnoldi / Resolvent-Adjoint** | [cda_resolvent_adjoint.hpp](../../backend/solver/native/include/cda_resolvent_adjoint.hpp), [cda_resolvent.py](../../backend/solver/cda_resolvent.py) | **CDA:** `J0 = 1.89e+02 → Jf = 6.60e-11` (28 Iter.), Parameter `[4.99999, 8.00000, 0.12000]` exakt rekonstruiert, Complex-Step **`1.05e-14`**.<br>**Resolvent/Arnoldi (`4×4×4` gekoppelt):** `λ = -2.6604 + 2.0024i`, `dσ/dθ` err **`1.68e-12`**, `G = 0.4617`, `dG/dθ` err **`2.86e-12`**, Biorthogonalität **`4.66e-18`**, Residuum **`6.30e-16`** | **PASS** |
| **TopOpt Konnektivitäts-Diffusionsfeld + Brinkman-$k\text{-}\omega$-SST-Adjoint** | [opt_brinkman_sst_connectivity.hpp](../../backend/solver/native/include/opt_brinkman_sst_connectivity.hpp), [topopt_advanced.py](../../backend/optimization/topopt_advanced.py) | **Konnektivität (schiefes `5×3×3`-Netz):** Insel-Spike `phi_max = 490.65`, CS Mode 0 **`3.19e-14`**, Mode 1 **`2.22e-16`**.<br>**Brinkman-SST:** `k_solid_ratio = 4.94e-4`, `omega_solid_ratio = 0.99164`, `nut_solid_max = 0.0`, CS **`1.01e-19`** | **PASS** |
| **Lizenzfreier Siemens-NX-`.prt`-Parser (`SPLMSSTR` + ISO-14306 JT v9.4)** | [_jt_codecs.py](../../backend/geometry/parsers/_jt_codecs.py), [jt_decoder.py](../../backend/geometry/parsers/jt_decoder.py), [prt_parser.py](../../backend/geometry/parsers/prt_parser.py) | **46 / 46** eingebettete LOD0-Streams fehlerfrei, `0` Multi-Edges, **isoliert ohne Begleit-`.stp`/`.stl` getestet**: `TestCAD.prt` (`8V / 12F`, `0.8 ms`, `5.48 nm` Fehler vs. STL), `BladeRev1CFD.prt` (`18` Körper, `1.806V / 3.466F`, `40.2 ms`), `BladeFullRev1CFD.prt` (`11/11` wasserdicht, `1.971V / 3.918F`, `82.4 ms`) | **PASS** |

## 2. C-ABI & Integration
- C-ABI: [cfd_solver_phase5i_abi.h](../../backend/solver/native/include/cfd_solver_phase5i_abi.h), [phase5i_advanced_kernels.cpp](../../backend/solver/native/src/phase5i_advanced_kernels.cpp)
- Integration: [pipeline.py](../../backend/geometry/pipeline.py) (`.prt` nutzt standardmäßig lizenzfreien `PRTParser` mit Fallback auf `CADBridge`), [backend/optimization/\_\_init\_\_.py](../../backend/optimization/__init__.py), [service.py](../../backend/ipc/service.py) (`geometry.preview_globe`).

## 3. Test-Verifikation
- `pytest tests/test_phase5i_ai_cda_topopt_prt.py -v` → **8 / 8 PASS (`1.28 s`)**
- Regression: `test_phase5h_ml_bridge_and_perf.py` (**11/11 PASS**), `test_fast_io_and_ipc_m5d.py` (PASS), `test_cad_e2e.py` (PASS).
