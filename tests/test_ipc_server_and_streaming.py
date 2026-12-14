"""Live end-to-end tests for `CfdIpcServer` (HTTP, NDJSON TCP, WebSocket, push)."""

import asyncio
import threading
import time
from typing import Any, Dict, Iterator, Optional

import pytest

from backend.ipc import CfdIpcClient, IpcHttpError, IpcRpcError
from backend.ipc.server import CfdIpcServer
from backend.ipc.service import IPCService

_TOKEN = "s3cret-token"
_OPT_PARAMS: Dict[str, Any] = {
    "mode": "shape_slsqp",
    "max_iters": 3,
    "mesh": {"nx": 4, "ny": 3, "nz": 2, "lx": 1.0, "ly": 0.6, "lz": 0.35,
             "wall_flux": 0.0},
}


class _ServerThread:
  """Runs a `CfdIpcServer` on its own asyncio loop in a daemon thread."""

  def __init__(self, auth_token: Optional[str]) -> None:
    self.service = IPCService()
    self.server = CfdIpcServer(self.service, host="127.0.0.1", port=0,
                               auth_token=auth_token)
    self._loop = asyncio.new_event_loop()
    self._ready = threading.Event()
    self._thread = threading.Thread(target=self._run, daemon=True)

  def _run(self) -> None:
    asyncio.set_event_loop(self._loop)
    self._loop.run_until_complete(self.server.start())
    self._ready.set()
    self._loop.run_forever()

  def start(self) -> int:
    self._thread.start()
    assert self._ready.wait(15.0), "server failed to start"
    return self.server.port

  def stop(self) -> None:
    fut = asyncio.run_coroutine_threadsafe(self.server.stop(), self._loop)
    fut.result(timeout=15.0)
    self._loop.call_soon_threadsafe(self._loop.stop)
    self._thread.join(timeout=10.0)
    self._loop.close()


def _start(auth_token: Optional[str]) -> Iterator[_ServerThread]:
  srv = _ServerThread(auth_token)
  srv.start()
  try:
    yield srv
  finally:
    srv.stop()


@pytest.fixture
def open_server() -> Iterator[_ServerThread]:
  yield from _start(None)


@pytest.fixture
def secure_server() -> Iterator[_ServerThread]:
  yield from _start(_TOKEN)


def _client(srv: _ServerThread, token: Optional[str] = None) -> CfdIpcClient:
  return CfdIpcClient("127.0.0.1", srv.server.port, auth_token=token,
                      timeout=20.0)


def _wait_completed(client: CfdIpcClient, job_id: str) -> Dict[str, Any]:
  deadline = time.monotonic() + 60.0
  status: Dict[str, Any] = {}
  while time.monotonic() < deadline:
    status = client.call("jobs.status", {"job_id": job_id})
    if status["status"] in ("completed", "failed", "cancelled"):
      return status
    time.sleep(0.1)
  raise AssertionError(f"job did not finish: {status}")


def test_ephemeral_port_bound(open_server: _ServerThread) -> None:
  assert open_server.server.port > 0
  assert open_server.server.is_running


def test_http_health_and_capabilities(open_server: _ServerThread) -> None:
  client = _client(open_server)
  try:
    health = client.health()
    assert health
    caps = client.capabilities()
    assert isinstance(caps, dict) and caps
    status, _ = client.http_get_raw("/does-not-exist")
    assert status == 404
  finally:
    client.close()


def test_tcp_ndjson_hello_and_capabilities(open_server: _ServerThread) -> None:
  client = _client(open_server)
  try:
    hello = client.call("system.hello", {})
    assert isinstance(hello, dict) and hello
    caps = client.call("optimization.capabilities", {})
    assert "shape_slsqp" in caps["modes"]
    with pytest.raises(IpcRpcError):
      client.call("no.such.method", {})
  finally:
    client.close()


def test_tcp_auth_enforced(secure_server: _ServerThread) -> None:
  anon = _client(secure_server)
  try:
    with pytest.raises(IpcRpcError) as exc:
      anon.call("system.hello", {})
    assert exc.value.code == -32000
  finally:
    anon.close()

  authed = _client(secure_server)
  try:
    authed.authenticate(_TOKEN)
    assert authed.call("system.hello", {})
  finally:
    authed.close()

  bad = _client(secure_server)
  try:
    with pytest.raises(IpcRpcError):
      bad.authenticate("wrong-token")
    with pytest.raises(IpcRpcError):
      bad.call("system.hello", {})
  finally:
    bad.close()


def test_http_and_ws_auth_enforced(secure_server: _ServerThread) -> None:
  client = _client(secure_server)
  try:
    status, _ = client.http_get_raw("/health")
    assert status == 401
    status, _ = client.http_get_raw("/health", auth_token="wrong")
    assert status == 401
    assert client.health(auth_token=_TOKEN)
    with pytest.raises(IpcHttpError) as exc:
      client.ws_connect()
    assert exc.value.status == 401
    client.ws_connect(auth_token=_TOKEN)
    assert client.ws_call("system.hello", {})
  finally:
    client.close()


def test_websocket_handshake_and_rpc(open_server: _ServerThread) -> None:
  client = _client(open_server)
  try:
    client.ws_connect()
    caps = client.ws_call("optimization.capabilities", {})
    assert "shape_slsqp" in caps["modes"]
    # Large payload exercises the 126/127 extended-length framing paths.
    big = dict(_OPT_PARAMS, padding="x" * 70000)
    started = client.ws_call("optimization.start", big)
    assert started["status"] in ("running", "queued", "pending")
    deadline = time.monotonic() + 60.0
    while time.monotonic() < deadline:
      st = client.ws_call("jobs.status", {"job_id": started["job_id"]})
      if st["status"] == "completed":
        break
      time.sleep(0.1)
    else:
      raise AssertionError("ws job did not complete")
  finally:
    client.close()


def test_async_job_lifecycle_and_live_push(open_server: _ServerThread) -> None:
  sub = _client(open_server)
  worker = _client(open_server)
  try:
    sub.call("system.hello", {})  # Connect so the subscriber is registered.
    t0 = time.monotonic()
    started = worker.call("optimization.start", _OPT_PARAMS)
    assert time.monotonic() - t0 < 5.0  # Non-blocking start.
    job_id = started["job_id"]
    assert started["mode"] == "shape_slsqp"

    final = _wait_completed(worker, job_id)
    assert final["status"] == "completed"

    listed = worker.call("jobs.list", {})
    assert any(j["job_id"] == job_id for j in listed["jobs"])

    hist = worker.call("telemetry.history", {"job_id": job_id})
    events = hist["events"]
    assert len(events) >= 1
    assert all(ev["monitors"]["n_nan_cells"] == 0 for ev in events)

    pushed = sub.read_events(timeout=2.0)
    live = [e for e in pushed if e.get("method") == "telemetry.event"]
    assert live, "no live telemetry.event pushed to subscriber"
    for note in live:
      assert note["jsonrpc"] == "2.0" and "id" not in note
      assert note["params"]["monitors"]["n_nan_cells"] == 0
      assert note["params"]["job_id"] == job_id
  finally:
    sub.close()
    worker.close()


def test_ws_live_push(open_server: _ServerThread) -> None:
  client = _client(open_server)
  try:
    client.ws_connect()
    started = client.ws_call("optimization.start", _OPT_PARAMS)
    seen = []
    deadline = time.monotonic() + 60.0
    while time.monotonic() < deadline and not seen:
      ev = client.ws_recv_event(timeout=1.0)
      if ev is not None and ev.get("method") == "telemetry.event":
        seen.append(ev)
    assert seen, "no telemetry.event received over WebSocket"
    assert seen[0]["params"]["monitors"]["n_nan_cells"] == 0
    assert seen[0]["params"]["job_id"] == started["job_id"]
  finally:
    client.close()


def test_unknown_job_is_rpc_error(open_server: _ServerThread) -> None:
  client = _client(open_server)
  try:
    with pytest.raises(IpcRpcError):
      client.call("jobs.status", {"job_id": "does-not-exist"})
  finally:
    client.close()
