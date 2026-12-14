"""Dual-transport IPC client for CFDSolver (TCP NDJSON, HTTP, RFC-6455 WebSocket).

Provides synchronous and `asyncio` helpers using Python stdlib only (`socket`,
`asyncio`, `http.client`, `hashlib`, `base64`, `struct`) so Python test suites,
CLI tools, and notebooks can communicate cleanly with `CfdIpcServer`.
"""

from __future__ import annotations

import asyncio
import base64
from collections import deque
import hashlib
import http.client
import json
import os
import socket
import struct
import time
from typing import Any, Deque, Dict, List, Optional, Tuple

_WS_GUID = "258EAFA5-E914-47DA-95CA-C5AB0DC85B11"
_OP_CONT, _OP_TEXT, _OP_BINARY, _OP_CLOSE, _OP_PING, _OP_PONG = (
    0x0, 0x1, 0x2, 0x8, 0x9, 0xA,
)


class IpcRpcError(RuntimeError):
    """Raised when the IPC server returns a JSON-RPC 2.0 error response."""

    def __init__(self, code: int, message: str, data: Any = None) -> None:
        super().__init__(f"JSON-RPC error {code}: {message}")
        self.code = code
        self.message = message
        self.data = data


class IpcHttpError(RuntimeError):
    """Raised when an HTTP or WebSocket upgrade request fails (status >= 400)."""

    def __init__(self, status: int, body: Any = None) -> None:
        super().__init__(f"HTTP error {status}: {body}")
        self.status = status
        self.body = body


def _encode_ws_frame(opcode: int, payload: bytes, mask: bool = True) -> bytes:
    """Encodes a single RFC-6455 WebSocket frame (client frames are masked)."""
    header = bytearray([0x80 | (opcode & 0x0F)])
    length = len(payload)
    mask_bit = 0x80 if mask else 0x00
    if length < 126:
        header.append(mask_bit | length)
    elif length < 65536:
        header.append(mask_bit | 126)
        header.extend(struct.pack("!H", length))
    else:
        header.append(mask_bit | 127)
        header.extend(struct.pack("!Q", length))
    if not mask:
        return bytes(header) + payload
    mask_key = os.urandom(4)
    header.extend(mask_key)
    return bytes(header) + bytes(b ^ mask_key[i & 3] for i, b in enumerate(payload))


def _unwrap_rpc_response(msg: Dict[str, Any]) -> Any:
    """Extracts `result` or raises `IpcRpcError` from a JSON-RPC 2.0 message."""
    if msg.get("error") is not None:
        err = msg["error"]
        raise IpcRpcError(
            int(err.get("code", -32603)),
            str(err.get("message", "Unknown RPC error")),
            err.get("data"),
        )
    return msg.get("result")


class CfdIpcClient:
    """Client for `CfdIpcServer` supporting TCP NDJSON, HTTP, and WebSocket."""

    def __init__(
        self,
        host: str = "127.0.0.1",
        port: int = 8765,
        auth_token: Optional[str] = None,
        timeout: float = 15.0,
    ) -> None:
        self.host = host
        self.port = int(port)
        self.timeout = float(timeout)
        self._auth_token: Optional[str] = auth_token
        self._req_id: int = 0

        self._tcp_sock: Optional[socket.socket] = None
        self._tcp_buf = bytearray()
        self._tcp_events: Deque[Dict[str, Any]] = deque()
        self._tcp_authenticated = False
        self._ws_sock: Optional[socket.socket] = None
        self._ws_buf = bytearray()
        self._ws_events: Deque[Dict[str, Any]] = deque()

    def __enter__(self) -> "CfdIpcClient":
        return self

    def __exit__(self, exc_type: Any, exc: Any, tb: Any) -> None:
        self.close()

    def _next_id(self) -> int:
        self._req_id += 1
        return self._req_id

    # TCP NDJSON transport
    def connect(self) -> None:
        """Opens the persistent TCP NDJSON socket if not already connected."""
        if self._tcp_sock is not None:
            return
        sock = socket.create_connection((self.host, self.port), timeout=self.timeout)
        sock.setsockopt(socket.IPPROTO_TCP, socket.TCP_NODELAY, 1)
        self._tcp_sock = sock
        self._tcp_buf.clear()
        self._tcp_authenticated = False

    def close_tcp(self) -> None:
        """Closes the TCP NDJSON socket if open."""
        if self._tcp_sock is not None:
            try:
                self._tcp_sock.close()
            except OSError:
                pass
            self._tcp_sock = None
        self._tcp_buf.clear()
        self._tcp_authenticated = False

    def _tcp_read_line(self, timeout: Optional[float]) -> Optional[str]:
        """Reads a single newline-delimited UTF-8 line from the TCP socket."""
        if self._tcp_sock is None:
            raise ConnectionError("TCP socket is not connected")
        deadline = None if timeout is None else (time.monotonic() + max(0.0, timeout))
        while True:
            nl_idx = self._tcp_buf.find(b"\n")
            if nl_idx != -1:
                raw = bytes(self._tcp_buf[:nl_idx])
                del self._tcp_buf[: nl_idx + 1]
                return raw.decode("utf-8", errors="replace").strip()

            if deadline is not None:
                remaining = deadline - time.monotonic()
                if remaining <= 0:
                    return None
                self._tcp_sock.settimeout(remaining)
            else:
                self._tcp_sock.settimeout(self.timeout)

            try:
                chunk = self._tcp_sock.recv(65536)
            except (socket.timeout, TimeoutError):
                return None
            if not chunk:
                if self._tcp_buf:
                    raw = bytes(self._tcp_buf)
                    self._tcp_buf.clear()
                    return raw.decode("utf-8", errors="replace").strip()
                raise ConnectionError("TCP connection closed by peer")
            self._tcp_buf.extend(chunk)

    def authenticate(self, token: str) -> Dict[str, Any]:
        """Authenticates the TCP NDJSON session via `auth.login` and stores token."""
        self._auth_token = token
        result = self.call("auth.login", {"token": token})
        self._tcp_authenticated = True
        return result

    def call(
        self,
        method: str,
        params: Optional[Dict[str, Any]] = None,
        *,
        timeout: Optional[float] = None,
    ) -> Any:
        """Sends a JSON-RPC 2.0 request over TCP NDJSON and returns its result."""
        self.connect()
        assert self._tcp_sock is not None

        req_id = self._next_id()
        req_params: Dict[str, Any] = dict(params) if params is not None else {}
        if (
            self._auth_token is not None
            and not self._tcp_authenticated
            and method != "auth.login"
            and "_auth_token" not in req_params
        ):
            req_params["_auth_token"] = self._auth_token

        payload = {"jsonrpc": "2.0", "method": method, "params": req_params, "id": req_id}
        eff_timeout = timeout if timeout is not None else self.timeout
        self._tcp_sock.settimeout(eff_timeout)
        self._tcp_sock.sendall((json.dumps(payload, separators=(",", ":")) + "\n").encode("utf-8"))

        deadline = time.monotonic() + eff_timeout
        while True:
            remaining = deadline - time.monotonic()
            if remaining <= 0:
                raise TimeoutError(f"Timed out waiting for RPC response to {method!r}")
            line = self._tcp_read_line(remaining)
            if line is None:
                raise TimeoutError(f"Timed out waiting for RPC response to {method!r}")
            if not line:
                continue
            msg = json.loads(line)
            if msg.get("id") != req_id:
                self._tcp_events.append(msg)
                continue
            return _unwrap_rpc_response(msg)

    def read_events(
        self,
        timeout: float = 0.5,
        max_events: Optional[int] = None,
    ) -> List[Dict[str, Any]]:
        """Reads buffered and incoming live push notifications over TCP NDJSON."""
        events: List[Dict[str, Any]] = []
        while self._tcp_events:
            events.append(self._tcp_events.popleft())
            if max_events is not None and len(events) >= max_events:
                return events
        if self._tcp_sock is None:
            return events

        deadline = time.monotonic() + max(0.0, timeout)
        while max_events is None or len(events) < max_events:
            remaining = deadline - time.monotonic()
            if remaining <= 0:
                break
            try:
                line = self._tcp_read_line(remaining)
            except ConnectionError:
                break
            if line is None:
                break
            if line:
                events.append(json.loads(line))
        return events

    # HTTP endpoints (/health, /capabilities)
    def http_get_raw(self, path: str, auth_token: Optional[str] = None) -> Tuple[int, Any]:
        """Performs an HTTP GET request and returns `(status_code, parsed_body)`."""
        conn = http.client.HTTPConnection(self.host, self.port, timeout=self.timeout)
        headers: Dict[str, str] = {"Accept": "application/json"}
        token = auth_token if auth_token is not None else self._auth_token
        if token is not None:
            headers["Authorization"] = f"Bearer {token}"
        try:
            conn.request("GET", path, headers=headers)
            resp = conn.getresponse()
            raw = resp.read().decode("utf-8", errors="replace")
            try:
                body: Any = json.loads(raw) if raw else {}
            except json.JSONDecodeError:
                body = raw
            return resp.status, body
        finally:
            conn.close()

    def health(self, auth_token: Optional[str] = None) -> Dict[str, Any]:
        """Fetches `GET /health` from `CfdIpcServer`."""
        status, body = self.http_get_raw("/health", auth_token=auth_token)
        if status >= 400:
            raise IpcHttpError(status, body)
        return body

    def capabilities(self, auth_token: Optional[str] = None) -> Dict[str, Any]:
        """Fetches `GET /capabilities` from `CfdIpcServer`."""
        status, body = self.http_get_raw("/capabilities", auth_token=auth_token)
        if status >= 400:
            raise IpcHttpError(status, body)
        return body

    # RFC-6455 WebSocket transport
    def ws_connect(self, path: str = "/ws", auth_token: Optional[str] = None) -> None:
        """Performs an RFC-6455 WebSocket handshake with `CfdIpcServer`."""
        self.ws_close()
        sock = socket.create_connection((self.host, self.port), timeout=self.timeout)
        sock.setsockopt(socket.IPPROTO_TCP, socket.TCP_NODELAY, 1)

        ws_key = base64.b64encode(os.urandom(16)).decode("ascii")
        expected_accept = base64.b64encode(
            hashlib.sha1((ws_key + _WS_GUID).encode("ascii")).digest()
        ).decode("ascii")

        token = auth_token if auth_token is not None else self._auth_token
        lines = [
            f"GET {path} HTTP/1.1",
            f"Host: {self.host}:{self.port}",
            "Upgrade: websocket",
            "Connection: Upgrade",
            f"Sec-WebSocket-Key: {ws_key}",
            "Sec-WebSocket-Version: 13",
        ]
        if token is not None:
            lines.append(f"Authorization: Bearer {token}")
        req_bytes = ("\r\n".join(lines) + "\r\n\r\n").encode("ascii")

        try:
            sock.sendall(req_bytes)
            buf, deadline, header_end = bytearray(), time.monotonic() + self.timeout, -1
            while header_end == -1:
                remaining = deadline - time.monotonic()
                if remaining <= 0:
                    raise TimeoutError("Timed out during WebSocket handshake")
                sock.settimeout(remaining)
                chunk = sock.recv(4096)
                if not chunk:
                    raise ConnectionError("Connection closed during WebSocket handshake")
                buf.extend(chunk)
                header_end = buf.find(b"\r\n\r\n")

            header_lines = bytes(buf[:header_end]).decode("iso-8859-1").split("\r\n")
            trailing = bytes(buf[header_end + 4 :])
            parts = header_lines[0].split(" ", 2)
            status_code = int(parts[1]) if len(parts) >= 2 else 500
            if status_code != 101:
                raise IpcHttpError(status_code, trailing.decode("utf-8", errors="replace"))
            headers = {
                k.strip().lower(): v.strip()
                for line in header_lines[1:]
                if ":" in line
                for k, v in [line.split(":", 1)]
            }
            if headers.get("sec-websocket-accept", "") != expected_accept:
                raise ConnectionError("Invalid Sec-WebSocket-Accept header")
            self._ws_sock, self._ws_buf = sock, bytearray(trailing)
            self._ws_events.clear()
        except Exception:
            try:
                sock.close()
            except OSError:
                pass
            raise

    def ws_close(self) -> None:
        """Sends a WebSocket close frame and closes the underlying socket."""
        if self._ws_sock is not None:
            try:
                self._ws_sock.sendall(_encode_ws_frame(_OP_CLOSE, b"", mask=True))
            except OSError:
                pass
            try:
                self._ws_sock.close()
            except OSError:
                pass
            self._ws_sock = None
        self._ws_buf.clear()

    def _ws_read_exact(self, n: int, deadline: float) -> Optional[bytes]:
        assert self._ws_sock is not None
        while len(self._ws_buf) < n:
            remaining = deadline - time.monotonic()
            if remaining <= 0:
                return None
            self._ws_sock.settimeout(remaining)
            try:
                chunk = self._ws_sock.recv(65536)
            except (socket.timeout, TimeoutError):
                return None
            if not chunk:
                raise ConnectionError("WebSocket closed by peer")
            self._ws_buf.extend(chunk)
        data = bytes(self._ws_buf[:n])
        del self._ws_buf[:n]
        return data

    def _ws_read_message(self, timeout: float) -> Optional[str]:
        """Reads one complete RFC-6455 text message (handling pings/fragments)."""
        if self._ws_sock is None:
            raise ConnectionError("WebSocket is not connected")
        deadline = time.monotonic() + max(0.0, timeout)
        fragments: List[bytes] = []
        while True:
            hdr = self._ws_read_exact(2, deadline)
            if hdr is None:
                return None
            fin, opcode = bool(hdr[0] & 0x80), hdr[0] & 0x0F
            masked, length = bool(hdr[1] & 0x80), hdr[1] & 0x7F
            if length == 126:
                ext = self._ws_read_exact(2, deadline)
                if ext is None:
                    return None
                length = struct.unpack("!H", ext)[0]
            elif length == 127:
                ext = self._ws_read_exact(8, deadline)
                if ext is None:
                    return None
                length = struct.unpack("!Q", ext)[0]
            mask_key = self._ws_read_exact(4, deadline) if masked else b""
            if masked and mask_key is None:
                return None
            payload = b""
            if length > 0:
                raw = self._ws_read_exact(length, deadline)
                if raw is None:
                    return None
                payload = (
                    bytes(b ^ mask_key[i & 3] for i, b in enumerate(raw))
                    if masked
                    else raw
                )
            if opcode == _OP_PING:
                self._ws_sock.sendall(_encode_ws_frame(_OP_PONG, payload, mask=True))
                continue
            if opcode == _OP_PONG:
                continue
            if opcode == _OP_CLOSE:
                self.ws_close()
                raise ConnectionError("WebSocket closed by server")
            if opcode in (_OP_TEXT, _OP_BINARY, _OP_CONT):
                fragments.append(payload)
                if fin:
                    return b"".join(fragments).decode("utf-8", errors="replace")

    def ws_call(
        self, method: str, params: Optional[Dict[str, Any]] = None, *, timeout: Optional[float] = None
    ) -> Any:
        """Sends a JSON-RPC 2.0 request over WebSocket and awaits its response."""
        if self._ws_sock is None:
            self.ws_connect()
        assert self._ws_sock is not None

        req_id = self._next_id()
        payload = {"jsonrpc": "2.0", "method": method, "params": dict(params or {}), "id": req_id}
        eff_timeout = timeout if timeout is not None else self.timeout
        self._ws_sock.settimeout(eff_timeout)
        self._ws_sock.sendall(
            _encode_ws_frame(_OP_TEXT, json.dumps(payload, separators=(",", ":")).encode("utf-8"), mask=True)
        )

        deadline = time.monotonic() + eff_timeout
        while True:
            remaining = deadline - time.monotonic()
            text = self._ws_read_message(remaining) if remaining > 0 else None
            if text is None:
                raise TimeoutError(f"Timed out waiting for WS response to {method!r}")
            msg = json.loads(text)
            if msg.get("id") != req_id:
                self._ws_events.append(msg)
                continue
            return _unwrap_rpc_response(msg)

    def ws_recv_event(self, timeout: float = 1.0) -> Optional[Dict[str, Any]]:
        """Receives the next buffered or incoming WebSocket push notification."""
        if self._ws_events:
            return self._ws_events.popleft()
        if self._ws_sock is None:
            return None
        try:
            text = self._ws_read_message(timeout)
        except ConnectionError:
            return None
        return json.loads(text) if text is not None else None

    # Asyncio helpers & cleanup
    async def async_call(self, method: str, params: Optional[Dict[str, Any]] = None, *, timeout: Optional[float] = None) -> Any:
        return await asyncio.to_thread(self.call, method, params, timeout=timeout)

    async def async_authenticate(self, token: str) -> Dict[str, Any]:
        return await asyncio.to_thread(self.authenticate, token)

    async def async_read_events(self, timeout: float = 0.5, max_events: Optional[int] = None) -> List[Dict[str, Any]]:
        return await asyncio.to_thread(self.read_events, timeout=timeout, max_events=max_events)

    async def async_health(self, auth_token: Optional[str] = None) -> Dict[str, Any]:
        return await asyncio.to_thread(self.health, auth_token=auth_token)

    async def async_capabilities(self, auth_token: Optional[str] = None) -> Dict[str, Any]:
        return await asyncio.to_thread(self.capabilities, auth_token=auth_token)

    async def async_ws_connect(self, path: str = "/ws", auth_token: Optional[str] = None) -> None:
        await asyncio.to_thread(self.ws_connect, path=path, auth_token=auth_token)

    async def async_ws_call(self, method: str, params: Optional[Dict[str, Any]] = None, *, timeout: Optional[float] = None) -> Any:
        return await asyncio.to_thread(self.ws_call, method, params, timeout=timeout)

    async def async_ws_recv_event(self, timeout: float = 1.0) -> Optional[Dict[str, Any]]:
        return await asyncio.to_thread(self.ws_recv_event, timeout=timeout)

    def close(self) -> None:
        """Closes both TCP and WebSocket connections."""
        self.close_tcp()
        self.ws_close()
