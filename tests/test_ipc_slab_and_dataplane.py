"""Gates for the CFDFLD04 SHM slab pool, GPU-IPC, chunk codec, async checkpoints."""

import os
import subprocess
import sys
import threading
import time
import uuid
from pathlib import Path
from typing import Iterator

import numpy as np
import pytest

from backend.ipc.async_checkpoint import (AsyncCheckpointWriter,
                                          read_checkpoint_snapshot)
from backend.ipc.remote_chunk_codec import (RemoteChunkCodecMode,
                                            decode_hilbert_chunks,
                                            encode_hilbert_chunks)

_REPO = Path(__file__).resolve().parent.parent


def _slab_api():
  try:
    from backend.ipc import shm_slab_client as mod
    mod.load_shm_slab_lib()
  except Exception as exc:  # pylint: disable=broad-except
    pytest.skip(f"foam_fast_io slab library unavailable: {exc}")
  return mod


@pytest.fixture
def pool_name() -> str:
  return f"cfdtest_{uuid.uuid4().hex[:12]}"


@pytest.fixture
def slab(pool_name: str) -> Iterator[tuple]:
  mod = _slab_api()
  pub = mod.ShmSlabPublisher(pool_name, pool_bytes=2 * 1024 * 1024)
  sub = mod.ShmSlabSubscriber(pool_name)
  try:
    yield pub, sub
  finally:
    sub.close()
    pub.close()


def test_slab_variable_size_payloads(slab) -> None:
  pub, sub = slab
  rng = np.random.default_rng(0)
  sizes = (64, 256 * 1024, 4096)
  for step, n in enumerate(sizes, start=1):
    blob = rng.integers(0, 256, n, dtype=np.uint8).tobytes()
    seq = pub.publish_bytes(step, 0.1 * step, blob)
    seq_r, step_r, t_r, data = sub.read_latest_bytes()
    assert (seq_r, step_r) == (seq, step)
    assert t_r == pytest.approx(0.1 * step)
    assert data == blob
  stats = sub.stats()
  assert stats.total_published == 3
  # Exact fit: stored bytes stay near payload sizes (no 3x max-size waste).
  assert stats.total_bytes_published < sum(sizes) + 3 * 256


def test_slab_multifield_zero_copy_and_refcounts(slab) -> None:
  pub, sub = slab
  p = np.linspace(0.0, 1.0, 1000)
  u = np.arange(3000, dtype=np.float64).reshape(1000, 3)
  pub.publish_fields(7, 0.5, {"p": p, "U": u})
  lease_a = sub.acquire_latest()
  lease_b = sub.acquire_latest()
  assert lease_a is not None and lease_b is not None
  try:
    assert sub.desc_refcount(lease_a.desc_idx) >= 2
    fields = lease_a.fields()
    assert np.array_equal(fields["p"], p)
    assert np.array_equal(fields["U"].reshape(1000, 3), u)
    assert not fields["p"].flags.writeable  # Read-only zero-copy view.
    assert lease_a.verify_crc()
  finally:
    lease_a.release()
    assert sub.desc_refcount(lease_b.desc_idx) >= 1
    lease_b.release()
  assert sub.stats().active_extents >= 0


def test_slab_no_torn_reads_under_concurrency(slab) -> None:
  pub, sub = slab
  stop = threading.Event()
  errors = []

  def reader() -> None:
    while not stop.is_set():
      res = sub.read_latest_bytes(verify_crc=True)
      if res is None:
        continue
      _, step, _, data = res
      if data != bytes([step % 251]) * len(data):
        errors.append(step)

  thread = threading.Thread(target=reader, daemon=True)
  thread.start()
  for step in range(1, 301):
    n = 64 + (step * 977) % 20000
    pub.publish_bytes(step, float(step), bytes([step % 251]) * n)
  time.sleep(0.05)
  stop.set()
  thread.join(timeout=5.0)
  assert not errors, f"torn reads at steps {errors[:5]}"


def test_slab_event_driven_wait(slab) -> None:
  pub, sub = slab
  assert sub.wait_for_next(0, timeout_ms=50) is None  # Timeout, no data.
  seq0 = pub.publish_bytes(1, 0.0, b"a" * 128)
  threading.Timer(0.1, lambda: pub.publish_bytes(2, 0.1, b"b" * 128)).start()
  t0 = time.perf_counter()
  got = sub.wait_for_next(seq0, timeout_ms=3000)
  elapsed = time.perf_counter() - t0
  assert got is not None and got > seq0
  assert elapsed < 1.5


_HOLDER = """
import sys, time
sys.path.insert(0, {root!r})
from backend.ipc.shm_slab_client import ShmSlabSubscriber
sub = ShmSlabSubscriber({name!r})
lease = sub.acquire_latest()
print("HELD", lease.desc_idx, flush=True)
time.sleep(60)
"""


def test_slab_dead_pid_immediate_reclaim(pool_name: str) -> None:
  mod = _slab_api()
  with mod.ShmSlabPublisher(pool_name, pool_bytes=1 << 20) as pub:
    pub.publish_bytes(1, 0.0, b"z" * 4096)
    code = _HOLDER.format(root=str(_REPO), name=pool_name)
    proc = subprocess.Popen([sys.executable, "-c", code],
                            stdout=subprocess.PIPE, text=True, cwd=str(_REPO))
    try:
      line = proc.stdout.readline()
      assert line.startswith("HELD"), line
      desc_idx = int(line.split()[1])
      assert pub.desc_refcount(desc_idx) >= 1
      proc.kill()
      proc.wait(timeout=10)
      t0 = time.perf_counter()
      reclaimed = pub.reclaim_dead()
      elapsed_ms = (time.perf_counter() - t0) * 1000.0
      assert reclaimed >= 1
      assert elapsed_ms < 250.0  # Far below the 5000 ms lease timeout.
      assert pub.desc_refcount(desc_idx) == 0
    finally:
      if proc.poll() is None:
        proc.kill()
      proc.stdout.close()


def test_gpu_ipc_multipath_verify() -> None:
  from backend.solver import gpu_ipc_bridge as bridge
  try:
    res = bridge.verify_gpu_ipc_multipath(n_elements=262144, n_chunks=4)
  except Exception as exc:  # pylint: disable=broad-except
    pytest.skip(f"CUDA GPU-IPC verification unavailable: {exc}")
  assert res.ipc_handle_exported == 1.0
  assert res.ipc_roundtrip_max_err < 1e-14
  assert res.cuda_graph_nodes >= 2
  assert res.bytes_transferred > 0
  desc = res.handle
  assert desc.is_valid
  assert len(desc.raw_handle_bytes) == bridge.GPU_IPC_HANDLE_SIZE
  assert desc.alignment_bytes == bridge.GPU_IPC_ALIGNMENT_BYTES
  assert isinstance(desc.to_wgpu_handoff_dict(), dict)


def _smooth_field(n: int = 65536) -> np.ndarray:
  x = np.linspace(0.0, 4.0 * np.pi, n)
  return 101325.0 + 500.0 * np.sin(x) * np.cos(0.3 * x)


def test_codec_roundtrip_ratio_and_binary_only() -> None:
  field = _smooth_field()
  frame, stats = encode_hilbert_chunks(field, chunk_size=8192)
  assert stats.compression_ratio > 1.5
  assert stats.max_rel_error < 1e-3
  assert frame[:8] == b"CFDFLD03"
  assert b"base64" not in frame.lower()
  assert not frame[64:].lstrip().startswith(b"{")  # No JSON payload.
  out = decode_hilbert_chunks(frame)
  assert out["n_values"] == field.size
  rel = np.max(np.abs(np.asarray(out["values"]) - field) / np.abs(field))
  assert rel < 1e-3


def test_codec_lossless_mode_and_corruption_detected() -> None:
  field = _smooth_field(20000)
  modes = [m for m in RemoteChunkCodecMode if "F32" in m.name]
  assert modes, "no lossless FP32 codec mode exposed"
  frame, _ = encode_hilbert_chunks(field.astype(np.float32), codec=modes[0])
  out = decode_hilbert_chunks(frame)
  assert np.array_equal(np.asarray(out["values"], dtype=np.float32),
                        field.astype(np.float32))
  frame, _ = encode_hilbert_chunks(field)
  bad = bytearray(frame)
  bad[len(bad) // 2] ^= 0xFF
  with pytest.raises(Exception):
    decode_hilbert_chunks(bytes(bad))


def test_async_checkpoint_nonblocking_backpressure_readback(
    tmp_path: Path) -> None:
  rng = np.random.default_rng(1)
  fields = {"p": rng.standard_normal(200000), "T": rng.standard_normal(200000)}
  with AsyncCheckpointWriter(tmp_path, max_queue_size=2,
                             backpressure="drop_oldest") as writer:
    t0 = time.perf_counter()
    for step in range(12):
      assert writer.submit(step, 0.01 * step, fields) in (True, False)
    submit_s = time.perf_counter() - t0
    assert writer.flush(timeout=30.0)
    metrics = writer.get_metrics()
  assert submit_s < 2.0
  assert metrics.submitted_count == 12
  assert metrics.written_count + metrics.dropped_count == 12
  assert metrics.written_count >= 1 and metrics.failed_count == 0
  snaps = sorted(p for p in tmp_path.iterdir() if p.suffix != ".json")
  assert snaps
  snap = read_checkpoint_snapshot(snaps[-1])
  assert np.array_equal(np.asarray(snap["fields"]["p"]), fields["p"])
  assert np.array_equal(np.asarray(snap["fields"]["T"]), fields["T"])


def test_async_checkpoint_block_policy_writes_all(tmp_path: Path) -> None:
  data = {"p": np.arange(1000, dtype=np.float64)}
  with AsyncCheckpointWriter(tmp_path, max_queue_size=1,
                             backpressure="block") as writer:
    for step in range(6):
      assert writer.submit(step, float(step), data)
    assert writer.flush(timeout=30.0)
    metrics = writer.get_metrics()
  assert metrics.written_count == 6 and metrics.dropped_count == 0
