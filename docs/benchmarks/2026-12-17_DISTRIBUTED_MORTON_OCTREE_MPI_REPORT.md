# Phase 5G Benchmark & Verification Report: Distributed Multi-Node Morton Octree (`MPI_Exscan` + `MPI_Alltoallv`)

**Datum:** 2026-12-17  
**Windows Loopback:** MSVC C++20 / CUDA 12.9 (`cfd_solver_native.dll`), `LocalRankComm`  
**Linux Real Multi-Process MPI:** WSL2 Ubuntu, OpenMPI `5.0.10` (`MPI-4.0`), `g++ 15.2.0` (`-O2 -std=c++20 -DCFD_ENABLE_MPI`)

---

## 1. Implementierte Architektur (`< 800` Zeilen pro Datei)

| Datei | Rolle |
| :--- | :--- |
| `backend/solver/native/include/mpi_comm_backend.hpp` | Erweitert `LocalRankComm` & `MpiRealComm` (`#ifdef CFD_ENABLE_MPI`) um `exscan_sum_i64` (`MPI_Exscan` mit Rank-0-Nullgarantie), `allreduce_sum_i64`, `allgather_pod_vec` (`MPI_Allgatherv`) und `alltoallv_pod_buckets` (`MPI_Alltoallv`) |
| `backend/solver/native/include/distributed_octree_morton.hpp` | Bit-exakte 16-Byte-`DistLeaf`-Struktur (1:1-Spiegel zu `cfd::octree::Leaf`), 57-Bit-3D-Morton-Codec, `MortonSplitter`, `GhostLeafRecord`, `find_leaf_containing_voxel`, `owner_rank_from_splitters` |
| `backend/solver/native/include/distributed_octree_mpi.hpp` | Vollständige 4-Stufen-Pipeline (gewichtete `P+1`-Morton-Splitter + `MPI_Alltoallv`-Migration, 1-Layer-Ghost-Austausch + iterative verteilte 2:1-Balance, `MPI_Exscan`-Global-IDs für Zellen & kanonische Faces, `FvmMeshLayout` `Seg0–Seg3`-Extraktion & FVM-Fluss-Paritätsorakel) |
| `backend/solver/native/include/cfd_solver_phase5e_abi.h` & `src/mpi_hpc_layer.cpp` | C-ABI-Export `cfd_solver_mpi_verify_distributed_octree` |
| `backend/solver/mpi_hpc.py` | Python-Binding `DistributedOctreeReport` & `verify_distributed_octree(...)` |
| `backend/solver/native/tests/mpi_octree_driver.cpp` | Eigenständiger C++20-OpenMPI-Multi-Process-Treiber (`mpirun -np 1/2/4/8`) |
| `tests/test_phase5g_distributed_octree.py` | Automatisierte Pytest-Suite (6 Tests, `2,14 s`) |

---

## 2. Verifikation A — Echter Multi-Process-OpenMPI-5.0-Run in WSL2 (`-DCFD_ENABLE_MPI`)

Echte getrennte OS-Prozesse mit nativem `MPI_Exscan`, `MPI_Alltoallv`, `MPI_Allgatherv`, `MPI_Allreduce`:

| `mpirun -np` | Gitter (`rx×ry×rz`, `lv`) | `global_leaves` | `global_faces` | `Seg2` / `Seg3` Halo-Faces | 64-Bit Morton-Hash | 2:1-Verletzungen | `flux_l2_norm` (12 Stellen) | `MPI_Exscan` lückenlos | Wall-Zeit |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`1`** | `4×4×4`, `lv=3` | **`11.110`** | **`34.434`** | `0` / `0` | `2542859139820909035` | **`0`** | `0.260784010707` | `true` | `89,38 ms` |
| **`2`** | `4×4×4`, `lv=3` | **`11.110`** | **`34.434`** | `1.346` / `160` | `2542859139820909035` | **`0`** | `0.260784010707` | `true` | **`56,28 ms`** (`1,59×`) |
| **`4`** | `4×4×4`, `lv=3` | **`11.110`** | **`34.434`** | `3.456` / `538` | `2542859139820909035` | **`0`** | `0.260784010707` | `true` | **`40,68 ms`** (`2,20×`) |
| **`8`** | `4×4×4`, `lv=3` | **`11.110`** | **`34.434`** | `5.468` / `986` | `2542859139820909035` | **`0`** | `0.260784010707` | `true` | **`35,66 ms`** (`2,51×`) |
| **`4`** | `6×6×6`, `lv=4` | **`202.250`** | **`620.571`** | `25.144` / `2.582` | `16919112520740778727` | **`0`** | `0.242415193943` | `true` | **`828,80 ms`** |

---

## 3. Verifikation B — Windows C++20/CUDA DLL & Pytest (`6/6 PASS` in `2,14 s`)

- `tools/dev.py build` → `cfd_mesher_native & cfd_solver_native Release (cuda=ON)` in `5,0 s` sauber gebaut & ABI-verifiziert.
- `pytest tests/test_phase5g_distributed_octree.py -v` → **`6 passed in 2.14s`**:
  - `n_ranks = 1, 2, 4, 8`: `morton_key_mismatches == 0`, `balance_violations == 0`, `global_faces_nr == global_faces_1r`, `exscan_id_contiguous == True`, **`max_flux_diff_vs_1rank < 1e-13`**.
  - Gewichtete SFC-Lastverteilung verbessert die Unwucht auf `8` Ranks von `1,989` auf **`1,0004`** (nahezu ideal `1,000`).
  - Tiefes adaptives 3D-Gitter (`3×3×3`, `max_level=4`, `4` Ranks): **PASS** (`< 1e-13`).
