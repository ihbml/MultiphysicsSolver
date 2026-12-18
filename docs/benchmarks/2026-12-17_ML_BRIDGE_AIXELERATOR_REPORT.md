# Phase 5H Benchmark Report: Zero-Copy C++20 ML-Bridge (`ONNX Runtime` C-API / `AIxeleratorService`) & Pipeline-Optimierungen

- **Datum:** 2026-12-17
- **Plattform:** Windows 11 x64, MSVC 19.44 (`/O2 /arch:AVX2 /openmp`), CUDA 12.9 (`sm_61`), Python 3.14.7
- **Runtime:** Offizielles Microsoft ONNX Runtime Win64 C-API SDK `v1.20.1` (`ORT_API_VERSION = 20`, dynamisch via `LoadLibraryA` / `OrtGetApiBase()` geladen, 0 Link-Time-Abhängigkeit)

## 1. Architektur (`AIxeleratorService`-Prinzip)
- **Header & C-ABI:** [cfd_solver_phase5h_abi.h](../../backend/solver/native/include/cfd_solver_phase5h_abi.h), [ml_bridge_aixelerator.hpp](../../backend/solver/native/include/ml_bridge_aixelerator.hpp), [ml_bridge_poisson_precond.hpp](../../backend/solver/native/include/ml_bridge_poisson_precond.hpp), [ml_bridge_solver.cpp](../../backend/solver/native/src/ml_bridge_solver.cpp)
- **Python-Wrapper & Pure-Python ONNX-Opset-17-Builder:** [ml_bridge.py](../../backend/solver/ml_bridge.py), [onnx_mini_builder.py](../../backend/solver/onnx_mini_builder.py)
- **Fetcher:** [fetch_onnxruntime.py](../../tools/fetch_onnxruntime.py) (lädt das offizielle C-API-SDK idempotent nach `.cache/onnxruntime/` — gitignored, keine Binärdateien im Repo).

## 2. Live-Messwerte (Zero-Copy ORT C-API v20)

| Benchmark | Konfiguration | Messwert | Verifikation |
| :--- | :--- | :--- | :---: |
| **Zero-Copy FP32 Inferenz** (`[4096, 6] → [4096, 4]` 2-Layer MLP) | `CreateTensorWithDataAsOrtValue` (In + Out) | `infer_ms = 0.053 ms`, `total_ms = 0.054 ms` | **PASS** (`< 2.0 ms` Ziel, `zero_copy_in=True`, `zero_copy_out=True`) |
| **FP64 FVM-Bridge** (`[4096, 6] → [4096, 4]`) | Wiederverwendbarer 64-B-aligned `AlignedFloatVec`-Workspace | `infer_ms = 0.094 ms`, `total_ms = 0.109 ms` | **PASS** (`< 1e-5` vs. NumPy, 0 Heap-Allokationen nach Erstaufruf) |
| **SPMD `AIxeleratorService`** (8.192 Zellen, `n_ranks=1`) | 1 Workgroup | `total_ms = 0.270 ms`, `max_diff = 0.0` | **PASS** (bit-identisch) |
| **SPMD `AIxeleratorService`** (8.192 Zellen, `n_ranks=2, w=1`) | FP32 Gatherv → ORT → Scatterv | `total_ms = 0.149 ms`, `comm = 0.017 ms`, `max_diff = 0.0` | **PASS** (50 % Traffic-Ersparnis: `163.8 kB` vs. `327.7 kB`) |
| **SPMD `AIxeleratorService`** (8.192 Zellen, `n_ranks=4, w=2`) | 2 Workgroups (Round-Robin) | `total_ms = 0.161 ms`, `comm = 0.018 ms`, `max_diff = 0.0` | **PASS** (50 % Traffic-Ersparnis) |
| **SPMD `AIxeleratorService`** (8.192 Zellen, `n_ranks=8, w=2`) | 2 Workgroups (Round-Robin) | `total_ms = 0.165 ms`, `comm = 0.023 ms`, `max_diff = 0.0` | **PASS** (50 % Traffic-Ersparnis: `245.8 kB` vs. `491.5 kB`) |
| **AI Poisson-Vorkonditionierer (`BATransolver` in FGMRES)** | `8³ = 512` Zellen (3D Dirichlet Poisson) | **`19` vs. `32` Iters (-40.6 %)**, `res = 6.83e-11`, `ort_total = 0.090 ms` | **PASS** (`max_sol_err = 1.59e-11`) |
| **AI Poisson-Vorkonditionierer (`BATransolver` in FGMRES)** | `12³ = 1.728` Zellen (3D Dirichlet Poisson) | **`27` vs. `56` Iters (-51.8 %)**, `res = 8.78e-11`, `ort_total = 0.195 ms` | **PASS** (`max_sol_err = 1.84e-11`) |

## 3. Umgesetzte Pipeline-Optimierungen & Frontend-IPC-Fixes
1. **Lazy Python-BVH/KDTree in `CADMeshSDF`** ([_sdf_cad.py](../../backend/meshing/_sdf_cad.py)): Überspringt den Bau von `cKDTree`, `TriangleAABBTree` und Pseudonormalen-Tabellen komplett, solange die native C++20-SDF-DLL aktiv ist.
2. **Vektorisierte Kanten-Pseudonormalen & `np.argpartition`-BVH** ([_sdf_bvh.py](../../backend/meshing/_sdf_bvh.py)): Ersetzt die reine Python-Dreiecksschleife durch gepackte `int64`-Kantenkeys + `np.unique`/`np.add.at` und ersetzt `np.argsort` ($\mathcal{O}(N\log^2 N)$) im BVH-Aufbau durch `np.argpartition` ($\mathcal{O}(N\log N)$).
3. **Vektorisierte CAD-Volumen- & Adjoint-Gradienten** ([differentiable_cad.py](../../backend/geometry/differentiable_cad.py)): Ersetzt die `for tri in f_curr`-Schleife in `evaluate_regularization` durch vektorisierte NumPy-Operationen (`np.cross`, `np.einsum`, `np.add.at`).
4. **Skip unveränderter OpenFOAM-Dictionaries** ([case_generator.py](../../backend/core/case_generator.py)): `_write_if_changed` verhindert unnötiges Überschreiben identischer Dictionaries in Optimierungsschleifen.
5. **Frontend-IPC-Vertragsfixes & Vektorisierung** ([binary_buffers.py](../../backend/ipc/binary_buffers.py), [service.py](../../backend/ipc/service.py)): Vektorisierte Vertex-Normalen-Akkumulation (`np.add.at`), echte `face_group_id` + `patch_id_map` in `geometry.import` und `geometry.patches.update` (für `R32Uint`-Picking in `frontend/cockpit_rs/`), sowie atomares `output_buffer_path` auf `geometry.patches.update` und `mesh.generate` (`CFDMSH02`).

## 4. Test-Verifikation
- `pytest tests/test_phase5h_ml_bridge_and_perf.py -v` → **11 / 11 PASS (`0.74 s`)**
- Regression über `test_phase5g_distributed_octree.py`, `test_phase5f_rust_gateway.py`, `test_fast_io_and_ipc_m5d.py`, `test_ipc_multiphysics.py`, `test_ipc_server_and_streaming.py`, `test_ipc_slab_and_dataplane.py`, `test_geometry_sdf.py`, `test_wp2_mesh_sdf.py` → **104 / 104 PASS**.
