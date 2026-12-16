"""Python client & process helper for the Rust `cfd-gateway` & `cfd-worker` binaries.

Supports HTTP/HTTPS (with optional strict mTLS), JSON-RPC 2.0 over `/rpc`,
RFC-6455 WebSocket (`ws://` / `wss://` with mTLS) receiving binary `CFDFLD03`
Hilbert-chunk frames decoded via `backend.ipc.remote_chunk_codec.decode_hilbert_chunks`.
"""

from __future__ import annotations

import base64
import hashlib
import http.client
import json
import os
from pathlib import Path
import socket
import ssl
import struct
import subprocess
import time
from typing import Any, Dict, List, Optional, Tuple
from urllib.parse import urlparse

from backend.ipc.remote_chunk_codec import decode_hilbert_chunks

_WS_GUID = "258EAFA5-E914-47DA-95CA-C5AB0DC85B11"
_OP_CONT, _OP_TEXT, _OP_BINARY, _OP_CLOSE, _OP_PING, _OP_PONG = (
    0x0, 0x1, 0x2, 0x8, 0x9, 0xA,
)


def find_rust_gateway_bin(name: str = "cfd-gateway") -> Path:
    """Locates the compiled `cfd-gateway` or `cfd-worker` binary."""
    ext = ".exe" if os.name == "nt" else ""
    root = Path(__file__).resolve().parents[2]
    crate_dir = root / "backend" / "native_rust" / "cfd_cluster_gateway"
    candidates = [
        crate_dir / "target" / "release" / f"{name}{ext}",
        crate_dir / "target" / "debug" / f"{name}{ext}",
    ]
    for cand in candidates:
        if cand.is_file():
            return cand
    raise FileNotFoundError(
        f"Rust binary '{name}{ext}' not found under {crate_dir / 'target'}. "
        f"Build with: cargo build --release --manifest-path {crate_dir / 'Cargo.toml'}"
    )


def find_native_solver_lib() -> Optional[Path]:
    """Locates compiled `cfd_solver_native.dll` / `libcfd_solver_native.so`."""
    root = Path(__file__).resolve().parents[2]
    candidates = [
        root / "backend" / "solver" / "cfd_solver_native.dll",
        root / "backend" / "solver" / "libcfd_solver_native.so",
        root / "backend" / "solver" / "native" / "build" / "Release" / "cfd_solver_native.dll",
        root / "backend" / "solver" / "native" / "build" / "cfd_solver_native.dll",
        root / "backend" / "solver" / "native" / "build" / "libcfd_solver_native.so",
    ]
    for cand in candidates:
        if cand.is_file():
            return cand
    return None


def build_ssl_context(
    ca_cert: Optional[Path] = None,
    client_cert: Optional[Path] = None,
    client_key: Optional[Path] = None,
) -> ssl.SSLContext:
    """Creates a TLS 1.2+/1.3 client SSLContext (with optional mTLS client cert)."""
    ctx = ssl.create_default_context(ssl.Purpose.SERVER_AUTH)
    if ca_cert is not None:
        ctx.load_verify_locations(cafile=str(ca_cert))
    if client_cert is not None and client_key is not None:
        ctx.load_cert_chain(certfile=str(client_cert), keyfile=str(client_key))
    return ctx


class RustGatewayClient:
    """HTTP(S) + JSON-RPC + binary-CFDFLD03 WebSocket client for `cfd-gateway`."""

    def __init__(
        self,
        host: str = "127.0.0.1",
        port: int = 8765,
        *,
        auth_token: Optional[str] = None,
        ssl_context: Optional[ssl.SSLContext] = None,
        timeout: float = 15.0,
    ) -> None:
        self.host = host
        self.port = int(port)
        self.auth_token = auth_token
        self.ssl_context = ssl_context
        self.timeout = float(timeout)

    def _headers(self, extra: Optional[Dict[str, str]] = None) -> Dict[str, str]:
        hdrs: Dict[str, str] = {}
        if self.auth_token:
            hdrs["Authorization"] = f"Bearer {self.auth_token}"
        if extra:
            hdrs.update(extra)
        return hdrs

    def _http_request(
        self, method: str, path: str, body: Optional[bytes] = None, content_type: Optional[str] = None
    ) -> Tuple[int, bytes]:
        conn: http.client.HTTPConnection
        if self.ssl_context is not None:
            conn = http.client.HTTPSConnection(
                self.host, self.port, timeout=self.timeout, context=self.ssl_context
            )
        else:
            conn = http.client.HTTPConnection(self.host, self.port, timeout=self.timeout)
        try:
            extra = {"Content-Type": content_type} if content_type else None
            conn.request(method, path, body=body, headers=self._headers(extra))
            resp = conn.getresponse()
            return resp.status, resp.read()
        finally:
            conn.close()

    def health(self) -> Dict[str, Any]:
        status, data = self._http_request("GET", "/health")
        if status >= 400:
            raise RuntimeError(f"HTTP {status}: {data.decode('utf-8', errors='replace')}")
        return json.loads(data.decode("utf-8"))

    def capabilities(self) -> Dict[str, Any]:
        status, data = self._http_request("GET", "/capabilities")
        if status >= 400:
            raise RuntimeError(f"HTTP {status}: {data.decode('utf-8', errors='replace')}")
        return json.loads(data.decode("utf-8"))

    def workers(self) -> Dict[str, Any]:
        status, data = self._http_request("GET", "/workers")
        if status >= 400:
            raise RuntimeError(f"HTTP {status}: {data.decode('utf-8', errors='replace')}")
        return json.loads(data.decode("utf-8"))

    def rpc(self, method: str, params: Optional[Dict[str, Any]] = None, req_id: int = 1) -> Any:
        payload = json.dumps(
            {"jsonrpc": "2.0", "method": method, "params": params or {}, "id": req_id},
            separators=(",", ":"),
        ).encode("utf-8")
        status, data = self._http_request("POST", "/rpc", body=payload, content_type="application/json")
        if status >= 400:
            raise RuntimeError(f"HTTP {status}: {data.decode('utf-8', errors='replace')}")
        msg = json.loads(data.decode("utf-8"))
        if msg.get("error") is not None:
            err = msg["error"]
            raise RuntimeError(f"JSON-RPC {err.get('code')}: {err.get('message')}")
        return msg.get("result")

    def fetch_latest_field(self) -> Tuple[bytes, Dict[str, Any]]:
        """Downloads the latest raw binary `CFDFLD03` frame and decodes it."""
        status, raw = self._http_request("GET", "/field/latest")
        if status >= 400:
            raise RuntimeError(f"HTTP {status}: {raw.decode('utf-8', errors='replace')}")
        return raw, decode_hilbert_chunks(raw)

    def wait_for_job(self, job_id: str, timeout_s: float = 30.0, poll_s: float = 0.05) -> Dict[str, Any]:
        deadline = time.perf_counter() + timeout_s
        while time.perf_counter() < deadline:
            st = self.rpc("job.status", {"job_id": job_id})
            if st.get("status") in ("completed", "failed", "cancelled"):
                return st
            time.sleep(poll_s)
        raise TimeoutError(f"Job {job_id} did not finish within {timeout_s:.1f}s")

    def ws_collect_job_stream(
        self,
        job_type: str,
        params: Dict[str, Any],
        timeout_s: float = 20.0,
    ) -> Tuple[Dict[str, Any], List[Dict[str, Any]], List[bytes]]:
        """Connects via RFC-6455 WS/WSS, submits `cluster.submit`, collects telemetry + binary frames."""
        raw_sock = socket.create_connection((self.host, self.port), timeout=self.timeout)
        sock: socket.socket = (
            self.ssl_context.wrap_socket(raw_sock, server_hostname=self.host)
            if self.ssl_context is not None
            else raw_sock
        )
        sock.settimeout(timeout_s)
        try:
            ws_key = base64.b64encode(os.urandom(16)).decode("ascii")
            req_lines = [
                "GET /ws HTTP/1.1",
                f"Host: {self.host}:{self.port}",
                "Upgrade: websocket",
                "Connection: Upgrade",
                f"Sec-WebSocket-Key: {ws_key}",
                "Sec-WebSocket-Version: 13",
            ]
            if self.auth_token:
                req_lines.append(f"Authorization: Bearer {self.auth_token}")
            sock.sendall(("\r\n".join(req_lines) + "\r\n\r\n").encode("ascii"))

            buf = b""
            while b"\r\n\r\n" not in buf:
                chunk = sock.recv(4096)
                if not chunk:
                    raise RuntimeError("WebSocket handshake closed prematurely")
                buf += chunk
            head, rest = buf.split(b"\r\n\r\n", 1)
            if b"101 " not in head.splitlines()[0]:
                raise RuntimeError(f"WebSocket upgrade rejected: {head.decode('latin1', errors='replace')}")

            submit_msg = json.dumps(
                {
                    "jsonrpc": "2.0",
                    "method": "cluster.submit",
                    "params": {"job_type": job_type, "params": params},
                    "id": 42,
                },
                separators=(",", ":"),
            ).encode("utf-8")
            sock.sendall(_encode_ws_client_frame(_OP_TEXT, submit_msg))

            reader = _WsBufReader(sock, rest)
            telemetry: List[Dict[str, Any]] = []
            binaries: List[bytes] = []
            job_id: Optional[str] = None
            final_result: Optional[Dict[str, Any]] = None
            deadline = time.perf_counter() + timeout_s

            while time.perf_counter() < deadline:
                opcode, payload = reader.read_message()
                if opcode == _OP_PING:
                    sock.sendall(_encode_ws_client_frame(_OP_PONG, payload))
                    continue
                if opcode == _OP_CLOSE:
                    break
                if opcode == _OP_BINARY:
                    binaries.append(payload)
                    continue
                if opcode == _OP_TEXT:
                    obj = json.loads(payload.decode("utf-8"))
                    if obj.get("id") == 42 and obj.get("result"):
                        job_id = obj["result"].get("job_id")
                    elif obj.get("method") == "telemetry.event":
                        ev = obj.get("params", {})
                        telemetry.append(ev)
                        if (
                            ev.get("event") in ("job.completed", "job.failed")
                            and (job_id is None or ev.get("job_id") == job_id)
                        ):
                            final_result = ev
                            if binaries or ev.get("event") == "job.failed":
                                break
            if final_result is None:
                raise TimeoutError("Did not receive job.completed over WebSocket")
            return final_result, telemetry, binaries
        finally:
            sock.close()


def _encode_ws_client_frame(opcode: int, payload: bytes) -> bytes:
    hdr = bytearray([0x80 | (opcode & 0x0F)])
    n = len(payload)
    if n < 126:
        hdr.append(0x80 | n)
    elif n < 65536:
        hdr.append(0x80 | 126)
        hdr.extend(struct.pack("!H", n))
    else:
        hdr.append(0x80 | 127)
        hdr.extend(struct.pack("!Q", n))
    mask = os.urandom(4)
    hdr.extend(mask)
    return bytes(hdr) + bytes(b ^ mask[i & 3] for i, b in enumerate(payload))


class _WsBufReader:
    def __init__(self, sock: socket.socket, initial: bytes) -> None:
        self._sock = sock
        self._buf = bytearray(initial)

    def _read_exact(self, n: int) -> bytes:
        while len(self._buf) < n:
            chunk = self._sock.recv(max(4096, n - len(self._buf)))
            if not chunk:
                raise EOFError("WebSocket closed")
            self._buf.extend(chunk)
        out = bytes(self._buf[:n])
        del self._buf[:n]
        return out

    def read_message(self) -> Tuple[int, bytes]:
        parts: List[bytes] = []
        first_op = _OP_TEXT
        while True:
            hdr = self._read_exact(2)
            fin = bool(hdr[0] & 0x80)
            op = hdr[0] & 0x0F
            masked = bool(hdr[1] & 0x80)
            length = hdr[1] & 0x7F
            if length == 126:
                length = struct.unpack("!H", self._read_exact(2))[0]
            elif length == 127:
                length = struct.unpack("!Q", self._read_exact(8))[0]
            mask = self._read_exact(4) if masked else b""
            data = self._read_exact(length) if length > 0 else b""
            if masked and data:
                data = bytes(b ^ mask[i & 3] for i, b in enumerate(data))
            if op in (_OP_PING, _OP_PONG, _OP_CLOSE):
                return op, data
            if not parts:
                first_op = op
            parts.append(data)
            if fin:
                return first_op, b"".join(parts)
