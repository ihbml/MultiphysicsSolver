# Phase 5F Benchmark & Validation Report: Rust IPC/Cluster Gateway, Headless Worker Daemon & Live GCP `e2-micro` Cluster Test

**Datum:** 2026-12-16  
**Branch / Basis:** `main` (auf Basis `a62b53e`)  
**Lokal:** Windows 11, 20-Core CPU, Rust `1.100.0`, C++20 `cfd_solver_native.dll`  
**Cloud-Node:** GCP Compute Engine `e2-micro` (`us-east1-b`, Projekt `imperial-octane-480623-n3`, Debian 12 `6.1.194-1`, 969 MB RAM, private VPC ohne externe IP via IAP-Tunnel)

---

## 1. Architektur & Implementierte Module

Neues Rust-Crate unter `backend/native_rust/cfd_cluster_gateway/` (alle Quelldateien strikt `< 800` Zeilen, 0 Compiler-Warnungen):

| Datei | Rolle |
| :--- | :--- |
| `backend/native_rust/cfd_cluster_gateway/Cargo.toml` | Crate-Definition (`tokio`, `axum 0.8`, `rustls 0.23` + `ring`, `tokio-tungstenite`, `rcgen`, `libloading`, `foam_fast_io`) |
| `src/protocol.rs` | 1:1-Spiegelung von `backend/ipc/protocol.py` (JSON-RPC 2.0, Fehlercodes `-32700..-32006`, Konstantzeit-Bearer-Check, Worker-Nachrichten) |
| `src/chunk_codec.rs` | Byte-kompatibler Rust-Codec für `CFDFLD03` (64-B-Header, 32-B-Hilbert-Chunk-Tabelle, `RAW_F32`, `FP16_XOR_ZLIB`, `F32_XOR_ZLIB`, CRC32 + Adler32 + CRC32C-16) |
| `src/tls.rs` | TLS 1.3 & striktes **mTLS** (`WebPkiClientVerifier`) + RFC-5280-AKI-konformer Zertifikatsgenerator (`--generate-mtls-dir`) |
| `src/solver_ffi.rs` | Dynamische `libloading`-FFI gegen `cfd_solver_native.dll` / `libcfd_solver_native.so` inkl. `cfd_solver_abi_layout_json()`-Prüfung + leichter Rust-FVM-Fallback für minimale Cloud-Nodes |
| `src/gateway_core.rs` + `src/gateway_stream.rs` | Single-Port-Multiplexer (HTTP `/health`, `/capabilities`, `/workers`, `/rpc`, `/field/latest`, RFC-6455 WebSocket `/ws`, `/`, `/ws/worker`, rohes TCP-NDJSON) mit optionalem mTLS + Bearer-Auth |
| `src/worker_core.rs` | Headless-Daemon: verbindet per `ws://`/`wss://` mTLS, publiziert lokale `CFDFLD04`-SHM-Slabs (`foam_fast_io::shm_slab::ShmSlabPool`) und streamt binäre `CFDFLD03`-Frames |
| `backend/ipc/rust_gateway_client.py` | Python-Client-Bridge für HTTP(S)/mTLS, JSON-RPC und binäre `CFDFLD03`-WebSocket-Streams |
| `tests/test_phase5f_rust_gateway.py` | End-to-End-Integrationstest-Suite (3 Tests, `1,15 s`) |

**Statische Linux-`x86_64-unknown-linux-musl`-Binaries (gebaut in WSL2 in `24,21 s`):**
- `cfd-gateway`: **`6,4 MB`** (0 glibc-Abhängigkeiten)
- `cfd-worker`: **`4,7 MB`** (0 glibc-Abhängigkeiten)

---

## 2. Lokale Windows-Verifikation (`3/3` PASS in `1,15 s`)

| Prüfung | Ergebnis | Details |
| :--- | :---: | :--- |
| Rust Unit-Tests (`cargo test`) | **PASS** (2/2) | `chunk_codec` (alle 3 Modi + CRC32/CRC32C-Korruptionschecks), `tls` (CA + Server + Client mTLS) |
| `CfdIpcClient` Drop-in-Kompatibilität | **PASS** | HTTP `/health` & `/capabilities`, TCP NDJSON (`auth.login`, `system.hello`), WebSocket RPC auf einem Port; falsches Token → `-32000` |
| Striktes mTLS (Positiv & Negativ) | **PASS** | Ohne Client-Cert → TLS-Handshake abgelehnt; falsches Bearer-Token → HTTP `401`; gültiges Client-Cert + Token → `tls_mode: "mtls"` |
| Live-FFI `cfd_solver_native.dll` (C++20) | **PASS** | `engine == "cfd_solver_native_cpp20"`, `cavity_flow` (`8×8×1` & `6×6×1`) über mTLS-WSS gelöst |
| Binärparität `CFDFLD03` (Rust → Python) | **PASS** | `FP16_XOR_ZLIB` & verlustfreies `F32_XOR_ZLIB` direkt von `decode_hilbert_chunks` mit CRC32 + Adler32 + CRC32C-16 dekodiert |
| Zero-Copy `CFDFLD04` SHM-Slab (Rust → Python) | **PASS** | `ShmSlabSubscriber` liest `u_mag` & `p` zero-copy (`np.allclose` auf `1e-6` identisch zu `F32_XOR_ZLIB`) |

---

## 3. Live-GCP-`e2-micro`-Cluster-Benchmarks (`us-east1-b`, Debian 12)

### Test A — Cloud-Native mTLS-Cluster + Linux `/dev/shm` direkt auf `e2-micro`

| Metrik | Gemessener Wert |
| :--- | :--- |
| **`cfd-gateway` RAM (VmRSS)** | **`5,29 MB`** |
| **`cfd-worker` RAM (VmRSS, inkl. 8 MB SHM-Pool)** | **`13,71 MB`** |
| **Linux `/dev/shm/cfdfld04_e2test`** | **`true`** (`shm_seq: 1, 2, 3`, 0-Copy SHM aktiv) |
| **32×32 Cavity (1.024 Zellen, `FP16_XOR_ZLIB`)** | **`19,86 ms`** Wall (`2,74 ms` Solve, `2,56 ms` Encode), `2.117 B` vs `4.096 B` (`1,93×`), `u_mag_max = 0,90301` |
| **25.000 Zellen `FP16_XOR_ZLIB` (`CFDFLD03`)** | **`22.025 B`** vs `100.000 B` Raw (**`4,54×`** Kompression), Encode **`6,42 ms`**, `max_rel_err = 1,95e-4` |
| **25.000 Zellen `F32_XOR_ZLIB` (verlustfrei)** | **`58.980 B`** vs `100.000 B` Raw (**`1,70×`** verlustfrei), Encode **`8,07 ms`**, `max_abs_err = 0,0` |

### Test B — Transatlantischer mTLS-WSS-Cluster (Windows lokal ↔ GCP `us-east1-b` `e2-micro` über IAP-Reverse-SSH-Tunnel)

Lokales Windows-`cfd-gateway.exe` (`127.0.0.1:19443`, striktes mTLS + Bearer) ↔ IAP-Reverse-Tunnel (`-R 19443:127.0.0.1:19443`) ↔ Remote-`cfd-worker` auf `cfd-worker-e2micro-test` (`us-east1-b`) ↔ Python-Client `decode_hilbert_chunks` auf Windows:

| Job (ausgeführt auf GCP `us-east1-b`, dekodiert auf Windows) | E2E-RTT (transatlantisch) | Wire-Größe (`CFDFLD03`) | Kompression | Integrität (Windows Python) |
| :--- | :---: | :---: | :---: | :---: |
| **Worker-Registrierung (IAP + mTLS WSS)** | `5,31 s` | — | — | `worker_id: gcp-us-east1-e2micro` |
| **32×32 Cavity (`FP16_XOR_ZLIB`)** | **`119,07 ms`** | `1.804 B` (Raw `4.096 B`) | **`2,27×`** | CRC32 + Adler32 + CRC32C-16 **PASS** (`u_mag_max = 0,90301`) |
| **25.000 Zellen (`FP16_XOR_ZLIB`)** | **`275,26 ms`** | `22.025 B` (Raw `100.000 B`) | **`4,54×`** | CRC32 + Adler32 + CRC32C-16 **PASS** (`max_rel_err = 1,95e-4`) |
| **25.000 Zellen (`F32_XOR_ZLIB` verlustfrei)** | **`381,74 ms`** | `58.980 B` (Raw `100.000 B`) | **`1,70×`** | CRC32 + Adler32 + CRC32C-16 **PASS** (`max_abs_err = 0,0`) |

---

## 4. Cloud-Hygiene / Teardown
- Die temporäre Test-VM `cfd-worker-e2micro-test` (`us-east1-b`) wurde unmittelbar nach Test B via `google-compute-engine/delete_instance` gelöscht (`list_instances` verifiziert: **0 laufende VMs**).
