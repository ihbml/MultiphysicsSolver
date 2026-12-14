"""Dual-transport async IPC server for CFDSolver (TCP NDJSON, HTTP, WebSocket).

Exposes a single-port `asyncio` server (`CfdIpcServer`) that auto-detects raw
newline-delimited JSON-RPC 2.0 (NDJSON) TCP connections vs HTTP/1.1 requests
(`GET /health`, `GET /capabilities`, and RFC-6455 `Upgrade: websocket`) on the
first line of each connection. Uses Python stdlib only plus `backend.ipc`.
"""

from __future__ import annotations

import asyncio
import base64
import hashlib
import hmac
import json
import logging
import struct
import sys
from typing import Any, Dict, List, Optional, Set, TextIO, Tuple

from .protocol import (
    INTERNAL_ERROR,
    make_error_response,
    make_success_response,
    parse_jsonrpc_request,
    serialize_ndjson,
)
from .service import IPCService

logger = logging.getLogger("CFD_IPC.server")

ERR_UNAUTHORIZED = -32000
_WS_GUID = "258EAFA5-E914-47DA-95CA-C5AB0DC85B11"
_OP_CONT, _OP_TEXT, _OP_BINARY, _OP_CLOSE, _OP_PING, _OP_PONG = (
    0x0, 0x1, 0x2, 0x8, 0x9, 0xA,
)
_HTTP_METHODS = (b"GET ", b"HEAD ", b"POST ", b"PUT ", b"DELETE ", b"OPTIONS ")
_MAX_WS_PAYLOAD_BYTES = 64 * 1024 * 1024
_MAX_SUBSCRIBER_QUEUE = 512


def _encode_ws_frame(opcode: int, payload: bytes) -> bytes:
    """Encodes an unmasked server-to-client RFC-6455 WebSocket frame."""
    header = bytearray([0x80 | (opcode & 0x0F)])
    length = len(payload)
    if length < 126:
        header.append(length)
    elif length < 65536:
        header.append(126)
        header.extend(struct.pack("!H", length))
    else:
        header.append(127)
        header.extend(struct.pack("!Q", length))
    return bytes(header) + payload


def _build_http_response(
    status_code: int,
    reason: str,
    body: Any,
    extra_headers: Optional[Dict[str, str]] = None,
) -> bytes:
    """Builds an HTTP/1.1 JSON response with explicit Content-Length."""
    if isinstance(body, (bytes, bytearray)):
        body_bytes, content_type = bytes(body), "application/octet-stream"
    elif isinstance(body, str):
        body_bytes, content_type = body.encode("utf-8"), "text/plain; charset=utf-8"
    else:
        body_bytes = json.dumps(body, separators=(",", ":")).encode("utf-8")
        content_type = "application/json"

    headers = {
        "Content-Type": content_type,
        "Content-Length": str(len(body_bytes)),
        "Connection": "close",
    }
    if extra_headers:
        headers.update(extra_headers)
    head = [f"HTTP/1.1 {status_code} {reason}", *(f"{k}: {v}" for k, v in headers.items())]
    return ("\r\n".join(head) + "\r\n\r\n").encode("ascii") + body_bytes


def _is_http_request_line(first_line: bytes) -> bool:
    """Returns True if `first_line` looks like an HTTP/1.x request line."""
    return first_line.startswith(_HTTP_METHODS) and b"HTTP/1." in first_line


def _extract_bearer_token(headers: Dict[str, str]) -> Optional[str]:
    """Extracts the token from an `Authorization: Bearer <token>` header."""
    parts = headers.get("authorization", "").split(None, 1)
    if len(parts) == 2 and parts[0].lower() == "bearer":
        return parts[1].strip()
    return None


async def _write_and_close(writer: asyncio.StreamWriter, payload: bytes) -> None:
    """Writes an HTTP response payload, drains, and closes the stream writer."""
    writer.write(payload)
    await writer.drain()
    writer.close()
    await writer.wait_closed()


class _ClientSession:
    """Serialized writer queue for a connected TCP NDJSON or WebSocket client."""

    def __init__(
        self, writer: asyncio.StreamWriter, transport_kind: str, authenticated: bool
    ) -> None:
        self.writer = writer
        self.transport_kind = transport_kind
        self.authenticated = authenticated
        self._queue: asyncio.Queue[Optional[bytes]] = asyncio.Queue(
            maxsize=_MAX_SUBSCRIBER_QUEUE
        )
        self._closed = False
        self._writer_task: asyncio.Task[None] = asyncio.create_task(self._drain_loop())

    async def _drain_loop(self) -> None:
        try:
            while True:
                payload = await self._queue.get()
                if payload is None:
                    break
                self.writer.write(payload)
                await self.writer.drain()
        except (ConnectionError, OSError, asyncio.CancelledError):
            pass
        finally:
            self._closed = True

    async def send_bytes(self, data: bytes) -> None:
        """Queues a response payload and waits if the client queue is full."""
        if not self._closed:
            await self._queue.put(data)

    def enqueue_event(self, data: bytes) -> None:
        """Non-blocking push of a telemetry broadcast frame (drops if full)."""
        if self._closed or not self.authenticated:
            return
        try:
            self._queue.put_nowait(data)
        except asyncio.QueueFull:
            logger.debug("Dropping telemetry event for slow %s client", self.transport_kind)

    async def close(self) -> None:
        """Flushes pending frames if possible and closes the underlying socket."""
        if not self._closed:
            self._closed = True
            try:
                self._queue.put_nowait(None)
            except asyncio.QueueFull:
                self._writer_task.cancel()
        try:
            await asyncio.wait_for(self._writer_task, timeout=1.0)
        except (asyncio.TimeoutError, asyncio.CancelledError):
            self._writer_task.cancel()
        try:
            self.writer.close()
            await self.writer.wait_closed()
        except (ConnectionError, OSError):
            pass


class CfdIpcServer:
    """Single-port async server supporting TCP NDJSON, HTTP, and WebSocket."""

    def __init__(
        self,
        service: IPCService,
        host: str = "127.0.0.1",
        port: int = 0,
        auth_token: Optional[str] = None,
    ) -> None:
        self._service = service
        self.host = host
        self._requested_port = int(port)
        self.port: int = int(port)
        self._auth_token: Optional[str] = auth_token if auth_token else None

        self._server: Optional[asyncio.AbstractServer] = None
        self._loop: Optional[asyncio.AbstractEventLoop] = None
        self._sessions: Set[_ClientSession] = set()
        self._client_tasks: Set[asyncio.Task[None]] = set()
        self._bind_event_publisher()

    def _bind_event_publisher(self) -> None:
        """Hooks `publish_event` into `IPCService` if supported."""
        setter = getattr(self._service, "set_event_publisher", None)
        if callable(setter):
            setter(self.publish_event)

    @property
    def is_running(self) -> bool:
        """Returns True while the underlying asyncio server is listening."""
        return self._server is not None and self._server.is_serving()

    async def __aenter__(self) -> "CfdIpcServer":
        await self.start()
        return self

    async def __aexit__(self, exc_type: Any, exc: Any, tb: Any) -> None:
        await self.stop()

    async def start(self) -> None:
        """Starts listening and updates `self.port` with the bound port."""
        if self._server is not None:
            return
        self._loop = asyncio.get_running_loop()
        self._bind_event_publisher()
        self._server = await asyncio.start_server(
            self._on_client_connected, host=self.host, port=self._requested_port
        )
        if self._server.sockets:
            self.port = int(self._server.sockets[0].getsockname()[1])
        logger.info("CfdIpcServer listening on %s:%d", self.host, self.port)

    async def stop(self) -> None:
        """Gracefully stops the server and closes all active client sessions."""
        setter = getattr(self._service, "set_event_publisher", None)
        if callable(setter):
            setter(None)

        server, self._server = self._server, None
        if server is not None:
            server.close()

        sessions = list(self._sessions)
        self._sessions.clear()
        for session in sessions:
            await session.close()

        tasks = list(self._client_tasks)
        for task in tasks:
            if not task.done():
                task.cancel()
        if tasks:
            await asyncio.gather(*tasks, return_exceptions=True)
        self._client_tasks.clear()

        if server is not None:
            await server.wait_closed()
        self._loop = None
        logger.info("CfdIpcServer stopped")

    async def serve_forever(self) -> None:
        """Starts the server if needed and serves until cancelled."""
        if self._server is None:
            await self.start()
        assert self._server is not None
        async with self._server:
            await self._server.serve_forever()

    def publish_event(self, event: Dict[str, Any]) -> None:
        """Thread-safe broadcast of a telemetry event to all subscribed clients."""
        loop = self._loop
        if loop is None or loop.is_closed():
            return
        notification = {"jsonrpc": "2.0", "method": "telemetry.event", "params": event}
        raw_json = json.dumps(notification, separators=(",", ":"))
        ndjson_bytes = (raw_json + "\n").encode("utf-8")
        ws_frame = _encode_ws_frame(_OP_TEXT, raw_json.encode("utf-8"))
        try:
            loop.call_soon_threadsafe(self._broadcast_on_loop, ndjson_bytes, ws_frame)
        except RuntimeError:
            pass

    def _broadcast_on_loop(self, ndjson_bytes: bytes, ws_frame: bytes) -> None:
        for session in list(self._sessions):
            session.enqueue_event(
                ws_frame if session.transport_kind == "ws" else ndjson_bytes
            )

    def _token_valid(self, candidate: Optional[str]) -> bool:
        if self._auth_token is None:
            return True
        return isinstance(candidate, str) and hmac.compare_digest(
            candidate, self._auth_token
        )

    def _on_client_connected(
        self, reader: asyncio.StreamReader, writer: asyncio.StreamWriter
    ) -> None:
        task = asyncio.create_task(self._handle_client(reader, writer))
        self._client_tasks.add(task)
        task.add_done_callback(self._client_tasks.discard)

    async def _handle_client(
        self, reader: asyncio.StreamReader, writer: asyncio.StreamWriter
    ) -> None:
        try:
            first_line = await reader.readline()
            if not first_line:
                writer.close()
                await writer.wait_closed()
                return
            if _is_http_request_line(first_line):
                await self._handle_http_or_ws(first_line, reader, writer)
            else:
                await self._handle_tcp_ndjson(first_line, reader, writer)
        except (ConnectionError, OSError, asyncio.CancelledError):
            try:
                writer.close()
            except OSError:
                pass
        except Exception as exc:
            logger.error("Unhandled client connection error: %s", exc, exc_info=True)
            try:
                writer.close()
            except OSError:
                pass

    # TCP NDJSON transport
    async def _handle_tcp_ndjson(
        self,
        first_line: bytes,
        reader: asyncio.StreamReader,
        writer: asyncio.StreamWriter,
    ) -> None:
        session = _ClientSession(writer, "tcp", authenticated=(self._auth_token is None))
        self._sessions.add(session)
        try:
            raw_line: bytes = first_line
            while raw_line:
                text = raw_line.decode("utf-8", errors="replace").strip()
                if text:
                    resp = await self._dispatch_jsonrpc(text, session)
                    if resp is not None:
                        await session.send_bytes(resp.encode("utf-8"))
                raw_line = await reader.readline()
        finally:
            self._sessions.discard(session)
            await session.close()

    async def _dispatch_jsonrpc(
        self, raw_text: str, session: _ClientSession
    ) -> Optional[str]:
        """Authenticates and dispatches a single JSON-RPC 2.0 request line."""
        is_valid, method, params, req_id, err_resp = parse_jsonrpc_request(raw_text)
        if not is_valid:
            return serialize_ndjson(err_resp) if err_resp is not None else None

        if method == "auth.login":
            token = params.get("token") if isinstance(params, dict) else None
            if self._token_valid(token):
                session.authenticated = True
                if req_id is None:
                    return None
                return serialize_ndjson(
                    make_success_response({"authenticated": True}, req_id)
                )
            return serialize_ndjson(
                make_error_response(
                    ERR_UNAUTHORIZED, "Unauthorized: invalid bearer token", request_id=req_id
                )
            )

        forward_text = raw_text
        if self._auth_token is not None:
            inline_token = params.get("_auth_token") if isinstance(params, dict) else None
            if not session.authenticated:
                if self._token_valid(inline_token):
                    session.authenticated = True
                else:
                    return serialize_ndjson(
                        make_error_response(
                            ERR_UNAUTHORIZED,
                            "Unauthorized: valid bearer token required",
                            request_id=req_id,
                        )
                    )
            if isinstance(params, dict) and "_auth_token" in params:
                cleaned = {k: v for k, v in params.items() if k != "_auth_token"}
                req_obj: Dict[str, Any] = {
                    "jsonrpc": "2.0",
                    "method": method,
                    "params": cleaned,
                }
                if req_id is not None:
                    req_obj["id"] = req_id
                forward_text = json.dumps(req_obj, separators=(",", ":"))

        try:
            return await asyncio.to_thread(self._service.handle_request_str, forward_text)
        except Exception as exc:
            logger.error("RPC dispatch error: %s", exc, exc_info=True)
            return serialize_ndjson(
                make_error_response(
                    INTERNAL_ERROR, f"Internal server error: {exc}", request_id=req_id
                )
            )

    # HTTP (/health, /capabilities) + RFC-6455 WebSocket upgrade
    async def _handle_http_or_ws(
        self,
        request_line: bytes,
        reader: asyncio.StreamReader,
        writer: asyncio.StreamWriter,
    ) -> None:
        parts = request_line.decode("iso-8859-1", errors="replace").strip().split(" ")
        method = parts[0].upper() if parts else "GET"
        path = (parts[1] if len(parts) >= 2 else "/").split("?", 1)[0]

        headers: Dict[str, str] = {}
        while True:
            hdr_line = await reader.readline()
            if not hdr_line or hdr_line in (b"\r\n", b"\n"):
                break
            decoded = hdr_line.decode("iso-8859-1", errors="replace").strip()
            if ":" in decoded:
                key, value = decoded.split(":", 1)
                headers[key.strip().lower()] = value.strip()

        if self._auth_token is not None and not self._token_valid(
            _extract_bearer_token(headers)
        ):
            await _write_and_close(
                writer,
                _build_http_response(
                    401,
                    "Unauthorized",
                    {"error": "Unauthorized: valid Bearer token required"},
                    extra_headers={"WWW-Authenticate": "Bearer"},
                ),
            )
            return

        if headers.get("upgrade", "").lower() == "websocket":
            await self._handle_websocket(headers, reader, writer)
            return

        if method != "GET":
            resp = _build_http_response(
                405, "Method Not Allowed", {"error": f"Method {method} not allowed"}
            )
        elif path == "/health":
            resp = _build_http_response(
                200,
                "OK",
                {
                    "status": "ok",
                    "backend_version": self._service.BACKEND_VERSION,
                    "protocol_version": self._service.PROTOCOL_VERSION,
                    "host": self.host,
                    "port": self.port,
                    "clients": len(self._sessions),
                },
            )
        elif path == "/capabilities":
            resp = _build_http_response(200, "OK", await self._build_capabilities_payload())
        else:
            resp = _build_http_response(
                404, "Not Found", {"error": "Not found", "path": path}
            )
        await _write_and_close(writer, resp)

    async def _build_capabilities_payload(self) -> Dict[str, Any]:
        hello = await asyncio.to_thread(self._service.endpoint_system_hello, {})
        payload: Dict[str, Any] = dict(hello)
        payload["transports"] = ["tcp_ndjson", "http", "websocket"]
        if hasattr(self._service, "endpoint_optimization_capabilities"):
            payload["optimization"] = await asyncio.to_thread(
                self._service.endpoint_optimization_capabilities, {}
            )
        if hasattr(self._service, "endpoint_physics_capabilities"):
            payload["physics"] = await asyncio.to_thread(
                self._service.endpoint_physics_capabilities, {}
            )
        return payload

    async def _handle_websocket(
        self,
        headers: Dict[str, str],
        reader: asyncio.StreamReader,
        writer: asyncio.StreamWriter,
    ) -> None:
        ws_key = headers.get("sec-websocket-key", "")
        if not ws_key:
            await _write_and_close(
                writer,
                _build_http_response(400, "Bad Request", {"error": "Missing Sec-WebSocket-Key"}),
            )
            return

        accept = base64.b64encode(
            hashlib.sha1((ws_key + _WS_GUID).encode("ascii")).digest()
        ).decode("ascii")
        handshake = (
            "HTTP/1.1 101 Switching Protocols\r\n"
            "Upgrade: websocket\r\n"
            "Connection: Upgrade\r\n"
            f"Sec-WebSocket-Accept: {accept}\r\n\r\n"
        ).encode("ascii")
        writer.write(handshake)
        await writer.drain()

        session = _ClientSession(writer, "ws", authenticated=True)
        self._sessions.add(session)
        try:
            while True:
                message = await self._read_ws_message(reader, session)
                if message is None:
                    break
                text = message.strip()
                if not text:
                    continue
                resp = await self._dispatch_jsonrpc(text, session)
                if resp is not None:
                    await session.send_bytes(
                        _encode_ws_frame(_OP_TEXT, resp.rstrip("\n").encode("utf-8"))
                    )
        finally:
            self._sessions.discard(session)
            await session.close()

    async def _read_ws_frame(
        self, reader: asyncio.StreamReader
    ) -> Optional[Tuple[bool, int, bytes]]:
        """Reads and unmasks a single RFC-6455 WebSocket frame."""
        try:
            hdr = await reader.readexactly(2)
            fin, opcode = bool(hdr[0] & 0x80), hdr[0] & 0x0F
            masked, length = bool(hdr[1] & 0x80), hdr[1] & 0x7F
            if length == 126:
                length = struct.unpack("!H", await reader.readexactly(2))[0]
            elif length == 127:
                length = struct.unpack("!Q", await reader.readexactly(8))[0]
            if length > _MAX_WS_PAYLOAD_BYTES:
                return None
            mask_key = await reader.readexactly(4) if masked else b""
            raw = await reader.readexactly(length) if length > 0 else b""
        except asyncio.IncompleteReadError:
            return None

        payload = (
            bytes(b ^ mask_key[i & 3] for i, b in enumerate(raw)) if (masked and raw) else raw
        )
        return fin, opcode, payload

    async def _read_ws_message(
        self, reader: asyncio.StreamReader, session: _ClientSession
    ) -> Optional[str]:
        """Reads one complete RFC-6455 text/binary message (handling ping/close)."""
        fragments: List[bytes] = []
        while True:
            frame = await self._read_ws_frame(reader)
            if frame is None:
                return None
            fin, opcode, payload = frame
            if opcode == _OP_PING:
                await session.send_bytes(_encode_ws_frame(_OP_PONG, payload))
                continue
            if opcode == _OP_PONG:
                continue
            if opcode == _OP_CLOSE:
                await session.send_bytes(_encode_ws_frame(_OP_CLOSE, b""))
                return None
            if opcode in (_OP_TEXT, _OP_BINARY, _OP_CONT):
                fragments.append(payload)
                if fin:
                    return b"".join(fragments).decode("utf-8", errors="replace")


def serve_stdio(
    service: Optional[IPCService] = None,
    input_stream: Optional[TextIO] = None,
) -> None:
    """Runs the blocking stdio NDJSON JSON-RPC 2.0 server loop."""
    svc = service if service is not None else IPCService()
    svc.serve_stdio(input_stream=input_stream if input_stream is not None else sys.stdin)
