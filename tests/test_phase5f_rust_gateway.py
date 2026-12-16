"""Phase 5F integration tests for Rust `cfd-gateway` + `cfd-worker`.

Verifies:
1. Rust crate unit tests & < 800-line file budget.
2. Drop-in compatibility with existing `backend.ipc.client.CfdIpcClient`
   over HTTP (`/health`, `/capabilities`), TCP NDJSON (`auth.login`, `system.hello`),
   and WebSocket RPC on a single multiplexed port.
3. Strict mTLS enforcement (valid CA-signed client cert + Bearer token succeeds;
   missing client cert fails TLS handshake; bad Bearer token returns HTTP 401 / -32000).
4. Full 3-process live pipeline: `cfd-gateway` (mTLS) <-> `cfd-worker` (loaded
   against real `cfd_solver_native.dll` + publishing `CFDFLD04` SHM slab) <->
   Python client: submits `cavity_flow`, verifies `engine == "cfd_solver_native_cpp20"`,
   decodes streamed binary `CFDFLD03` Hilbert-chunk frame via Python
   `decode_hilbert_chunks` (CRC32 + Adler32 + CRC32C-16), and reads the local
   `CFDFLD04` SHM slab zero-copy via `ShmSlabSubscriber`.
"""

from __future__ import annotations

import os
from pathlib import Path
import socket
import ssl
import subprocess
import time
import uuid

import numpy as np
import pytest

from backend.ipc.client import CfdIpcClient, IpcRpcError
from backend.ipc.remote_chunk_codec import decode_hilbert_chunks
from backend.ipc.rust_gateway_client import (
    RustGatewayClient,
    build_ssl_context,
    find_native_solver_lib,
    find_rust_gateway_bin,
)
from backend.ipc.shm_slab_client import ShmSlabSubscriber

ROOT = Path(__file__).resolve().parents[1]
CRATE_DIR = ROOT / "backend" / "native_rust" / "cfd_cluster_gateway"


def _free_port() -> int:
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s:
        s.bind(("127.0.0.1", 0))
        return int(s.getsockname()[1])


def _wait_ready(proc: subprocess.Popen[str], timeout_s: float = 10.0) -> str:
    deadline = time.perf_counter() + timeout_s
    assert proc.stdout is not None
    while time.perf_counter() < deadline:
        line = proc.stdout.readline()
        if line.startswith("READY "):
            return line.strip()
        if proc.poll() is not None:
            err = proc.stderr.read() if proc.stderr else ""
            raise RuntimeError(f"Process exited early ({proc.returncode}): {err}")
    raise TimeoutError("Timed out waiting for READY line from cfd-gateway")


def test_p5f_line_budget_and_binaries_exist() -> None:
    """All Phase 5F Rust & Python files stay under the 800-line ratchet."""
    files = [
        CRATE_DIR / "src" / "lib.rs",
        CRATE_DIR / "src" / "protocol.rs",
        CRATE_DIR / "src" / "chunk_codec.rs",
        CRATE_DIR / "src" / "tls.rs",
        CRATE_DIR / "src" / "solver_ffi.rs",
        CRATE_DIR / "src" / "gateway_core.rs",
        CRATE_DIR / "src" / "gateway_stream.rs",
        CRATE_DIR / "src" / "worker_core.rs",
        CRATE_DIR / "src" / "bin" / "gateway.rs",
        CRATE_DIR / "src" / "bin" / "worker.rs",
        ROOT / "backend" / "ipc" / "rust_gateway_client.py",
        Path(__file__),
    ]
    for fp in files:
        assert fp.is_file(), f"Missing {fp}"
        nlines = len(fp.read_text(encoding="utf-8").splitlines())
        assert nlines < 800, f"{fp} exceeded 800 lines ({nlines})"

    assert find_rust_gateway_bin("cfd-gateway").is_file()
    assert find_rust_gateway_bin("cfd-worker").is_file()


def test_p5f_dropin_compatibility_with_python_cfd_ipc_client() -> None:
    """Rust `cfd-gateway` is a 1:1 drop-in for `CfdIpcClient` (HTTP, TCP NDJSON, WS)."""
    gw_bin = find_rust_gateway_bin("cfd-gateway")
    port = _free_port()
    token = "secret-rust-gw-token"
    proc = subprocess.Popen(
        [str(gw_bin), "--bind", f"127.0.0.1:{port}", "--auth-token", token],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    try:
        _wait_ready(proc)
        client = CfdIpcClient(host="127.0.0.1", port=port, auth_token=token, timeout=5.0)
        health = client.health()
        assert health["status"] == "ok"
        assert health["engine"] == "rust_tokio_axum"
        assert health["tls_mode"] == "none"

        caps = client.capabilities()
        assert "websocket" in caps["transports"]
        assert "CFDFLD03" in caps["binary_codecs"]
        assert "CFDFLD04" in caps["binary_codecs"]

        # Raw TCP NDJSON JSON-RPC 2.0 on the exact same port!
        client.connect()
        client.authenticate(token)
        hello_tcp = client.call("system.hello", {})
        assert hello_tcp["engine"] == "rust_tokio_axum"
        assert hello_tcp["protocol_version"] == "2.0"
        client.close_tcp()

        # RFC-6455 WebSocket JSON-RPC 2.0 on the exact same port!
        client.ws_connect()
        hello_ws = client.ws_call("system.hello", {})
        assert hello_ws["engine"] == "rust_tokio_axum"
        client.ws_close()

        # Unauthorized check: wrong token rejected on TCP NDJSON
        bad_client = CfdIpcClient(host="127.0.0.1", port=port, auth_token="wrong-token", timeout=5.0)
        bad_client.connect()
        try:
            with pytest.raises(IpcRpcError) as exc_info:
                bad_client.call("system.hello", {})
            assert exc_info.value.code == -32000
        finally:
            bad_client.close_tcp()
    finally:
        proc.terminate()
        try:
            proc.wait(timeout=5.0)
        except subprocess.TimeoutExpired:
            proc.kill()


def test_p5f_mtls_native_cpp20_worker_cfdfld03_and_cfdfld04_pipeline(tmp_path: Path) -> None:
    """Full 3-process live mTLS pipeline: gateway <-> native C++20 worker <-> Python client."""
    gw_bin = find_rust_gateway_bin("cfd-gateway")
    wk_bin = find_rust_gateway_bin("cfd-worker")
    solver_lib = find_native_solver_lib()
    assert solver_lib is not None and solver_lib.is_file(), "cfd_solver_native.dll not built"

    # 1. Generate ephemeral mTLS CA + server + client certificates via `cfd-gateway`
    cert_dir = tmp_path / "mtls"
    gen = subprocess.run(
        [str(gw_bin), "--generate-mtls-dir", str(cert_dir)],
        capture_output=True,
        text=True,
        check=True,
    )
    assert "GENERATED_MTLS_DIR" in gen.stdout
    ca_crt = cert_dir / "ca.crt"
    srv_crt = cert_dir / "server.crt"
    srv_key = cert_dir / "server.key"
    cli_crt = cert_dir / "client.crt"
    cli_key = cert_dir / "client.key"

    port = _free_port()
    token = f"mtls-tok-{uuid.uuid4().hex[:8]}"
    slab_name = f"p5f_{uuid.uuid4().hex[:8]}"

    gw_proc = subprocess.Popen(
        [
            str(gw_bin),
            "--bind", f"127.0.0.1:{port}",
            "--auth-token", token,
            "--tls-cert", str(srv_crt),
            "--tls-key", str(srv_key),
            "--tls-client-ca", str(ca_crt),
        ],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    wk_proc = None
    try:
        _wait_ready(gw_proc)

        # 2. Negative mTLS test: client WITHOUT client cert is rejected at TLS handshake
        no_cert_ctx = build_ssl_context(ca_cert=ca_crt)
        bad_tls_client = RustGatewayClient("127.0.0.1", port, auth_token=token, ssl_context=no_cert_ctx, timeout=5.0)
        with pytest.raises((ssl.SSLError, OSError, RuntimeError)):
            bad_tls_client.health()

        # 3. Negative Bearer test: valid mTLS cert + wrong token -> HTTP 401
        mtls_ctx = build_ssl_context(ca_cert=ca_crt, client_cert=cli_crt, client_key=cli_key)
        bad_tok_client = RustGatewayClient("127.0.0.1", port, auth_token="bad-token", ssl_context=mtls_ctx, timeout=5.0)
        with pytest.raises(RuntimeError, match="HTTP 401"):
            bad_tok_client.health()

        # 4. Positive mTLS health check
        client = RustGatewayClient("127.0.0.1", port, auth_token=token, ssl_context=mtls_ctx, timeout=15.0)
        health = client.health()
        assert health["status"] == "ok"
        assert health["tls_mode"] == "mtls"

        # 5. Spawn headless Rust `cfd-worker` with mTLS + real `cfd_solver_native.dll` + `CFDFLD04` SHM slab
        wk_proc = subprocess.Popen(
            [
                str(wk_bin),
                "--gateway-url", f"wss://127.0.0.1:{port}/ws/worker",
                "--worker-id", "win-native-worker-1",
                "--auth-token", token,
                "--solver-lib", str(solver_lib),
                "--shm-slab", slab_name,
                "--shm-pool-mb", "8",
                "--tls-ca", str(ca_crt),
                "--tls-cert", str(cli_crt),
                "--tls-key", str(cli_key),
                "--heartbeat-secs", "1",
            ],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )

        # Wait for worker registration
        deadline = time.perf_counter() + 10.0
        workers_list = []
        while time.perf_counter() < deadline:
            w = client.workers()
            if w["count"] >= 1:
                workers_list = w["workers"]
                break
            time.sleep(0.05)
        assert len(workers_list) == 1, f"Worker failed to register; stderr={wk_proc.stderr.read() if wk_proc.stderr else ''}"
        assert workers_list[0]["worker_id"] == "win-native-worker-1"
        assert workers_list[0]["native_solver_loaded"] is True
        assert workers_list[0]["engine"] == "cfd_solver_native_cpp20"

        # 6. Submit real C++20 lid-driven cavity job over mTLS WebSocket and collect binary CFDFLD03 stream!
        final_ev, telemetry, bin_frames = client.ws_collect_job_stream(
            "cavity_flow",
            {"nx": 8, "ny": 8, "nz": 1, "lid_u": 1.0, "mu": 0.01, "max_iters": 40, "codec": "fp16", "chunk_size": 32},
            timeout_s=20.0,
        )
        assert final_ev["event"] == "job.completed", f"Job failed: {final_ev}"
        res = final_ev["result"]
        assert res["engine"] == "cfd_solver_native_cpp20"
        assert res["n_cells"] == 64
        assert res["u_mag_max"] > 0.1 and np.isfinite(res["u_mag_max"])
        assert res["shm_slab_published"] is True
        assert len(bin_frames) >= 1

        # 7. Cross-language binary parity: decode Rust CFDFLD03 frame with Python `decode_hilbert_chunks`!
        decoded = decode_hilbert_chunks(bin_frames[0])
        assert decoded["n_values"] == 64
        assert decoded["compression"] == 1  # FP16_XOR_ZLIB
        vals = decoded["values"]
        assert vals.shape == (64,)
        assert np.all(np.isfinite(vals))
        assert float(np.max(vals)) == pytest.approx(float(res["u_mag_max"]), rel=5e-3)

        # 8. Also test lossless F32_XOR_ZLIB via HTTP `/field/latest`
        sub_res = client.rpc(
            "cluster.submit",
            {"job_type": "cavity_flow", "params": {"nx": 6, "ny": 6, "nz": 1, "max_iters": 20, "codec": "f32"}},
        )
        st = client.wait_for_job(sub_res["job_id"], timeout_s=15.0)
        assert st["status"] == "completed"
        raw_latest, dec_latest = client.fetch_latest_field()
        assert raw_latest[:8] == b"CFDFLD03"
        assert dec_latest["compression"] == 2  # F32_XOR_ZLIB
        assert dec_latest["n_values"] == 36
        assert np.all(np.isfinite(dec_latest["values"]))

        # 9. Verify local zero-copy `CFDFLD04` SHM slab published by Rust worker is readable by Python!
        sub = ShmSlabSubscriber(slab_name)
        try:
            lease = sub.acquire_latest()
            assert lease is not None
            fields = lease.fields()
            u_mag_shm = fields["u_mag"]
            p_shm = fields["p"]
            assert u_mag_shm.shape == (36,)
            assert p_shm.shape == (36,)
            assert np.all(np.isfinite(u_mag_shm))
            assert np.allclose(u_mag_shm, dec_latest["values"], rtol=1e-6, atol=1e-6)
            lease.release()
        finally:
            sub.close()
    finally:
        if wk_proc is not None:
            wk_proc.terminate()
            try:
                wk_proc.wait(timeout=5.0)
            except subprocess.TimeoutExpired:
                wk_proc.kill()
        gw_proc.terminate()
        try:
            gw_proc.wait(timeout=5.0)
        except subprocess.TimeoutExpired:
            gw_proc.kill()
