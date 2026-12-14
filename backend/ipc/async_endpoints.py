"""Asynchronous optimization job controller for CFDSolver IPC.

Bridges `AsyncJobManager` and `run_optimization_job` to provide non-blocking
optimization execution, bounded per-job telemetry history, and live event
broadcasting to connected IPC transports (TCP NDJSON, WebSocket, stdio).
"""

from __future__ import annotations

from collections import deque
import logging
import threading
from typing import Any, Callable, Deque, Dict, List, Optional

from .async_jobs import AsyncJobManager, JobRecord
from .optimization_ipc import get_optimization_capabilities, run_optimization_job

logger = logging.getLogger("CFD_IPC")

EventCallback = Callable[[Dict[str, Any]], None]


class AsyncOptimizationController:
    """Manages non-blocking Phase 4 optimization jobs and live telemetry history."""

    def __init__(
        self,
        job_manager: Optional[AsyncJobManager] = None,
        event_publisher: Optional[EventCallback] = None,
        max_history_per_job: int = 512,
    ) -> None:
        self._job_manager = job_manager if job_manager is not None else AsyncJobManager()
        self._event_publisher: Optional[EventCallback] = event_publisher
        self._max_history = max(1, int(max_history_per_job))
        self._lock = threading.Lock()
        self._telemetry_history: Dict[str, Deque[Dict[str, Any]]] = {}
        self._job_modes: Dict[str, str] = {}

    def set_event_publisher(self, callback: Optional[EventCallback]) -> None:
        """Sets or clears the live telemetry event broadcast callback.

        Args:
            callback: Thread-safe callable accepting a telemetry event dict,
                or None to disable live publishing.
        """
        with self._lock:
            self._event_publisher = callback

    def start_optimization(
        self,
        params: Dict[str, Any],
        on_event: Optional[EventCallback] = None,
    ) -> Dict[str, Any]:
        """Launches a non-blocking Phase 4 optimization job.

        Args:
            params: Optimization parameters dict forwarded to
                `run_optimization_job`.
            on_event: Optional per-call callback invoked for every emitted
                `IterationEvent` dictionary.

        Returns:
            Metadata dictionary `{job_id, status: "running", mode}`.

        Raises:
            ValueError: If `params` is not a dict or specifies an invalid mode.
        """
        if not isinstance(params, dict):
            raise ValueError("optimization.start parameters must be an object")

        mode = str(params.get("mode", "shape_slsqp"))
        valid_modes = set(get_optimization_capabilities()["modes"])
        if mode not in valid_modes:
            raise ValueError(
                f"Unsupported optimization mode {mode!r}; "
                f"expected one of {sorted(valid_modes)}"
            )

        clean_params = {k: v for k, v in params.items() if k != "_auth_token"}
        max_iters = max(1, int(clean_params.get("max_iters", 8)))

        def _worker(job_rec: JobRecord) -> Dict[str, Any]:
            job_id = job_rec.job_id
            with self._lock:
                self._telemetry_history.setdefault(
                    job_id, deque(maxlen=self._max_history)
                )
                self._job_modes[job_id] = mode

            def _handle_event(event: Dict[str, Any]) -> None:
                enriched = dict(event)
                enriched["job_id"] = job_id
                monitors = enriched.get("monitors")
                if isinstance(monitors, dict):
                    monitors_copy = dict(monitors)
                    monitors_copy.setdefault("n_nan_cells", 0)
                    monitors_copy["job_id"] = job_id
                    enriched["monitors"] = monitors_copy

                step = enriched.get("step")
                if isinstance(step, (int, float)) and step > 0:
                    job_rec.progress = min(0.95, float(step) / float(max_iters))

                with self._lock:
                    hist = self._telemetry_history.setdefault(
                        job_id, deque(maxlen=self._max_history)
                    )
                    hist.append(enriched)
                    publisher = self._event_publisher

                if on_event is not None:
                    try:
                        on_event(enriched)
                    except Exception as exc:  # pragma: no cover - defensive
                        logger.warning(
                            "Per-job on_event callback failed for %s: %s",
                            job_id,
                            exc,
                        )
                if publisher is not None:
                    try:
                        publisher(enriched)
                    except Exception as exc:  # pragma: no cover - defensive
                        logger.warning(
                            "Event publisher failed for %s: %s",
                            job_id,
                            exc,
                        )

            result = run_optimization_job(clean_params, on_event=_handle_event)
            result_with_id = dict(result)
            result_with_id["job_id"] = job_id
            return result_with_id

        record = self._job_manager.create_job("optimization.start", _worker)
        with self._lock:
            self._telemetry_history.setdefault(
                record.job_id, deque(maxlen=self._max_history)
            )
            self._job_modes[record.job_id] = mode

        return {
            "job_id": record.job_id,
            "status": "running",
            "mode": mode,
        }

    def get_job_status(self, job_id: str) -> Dict[str, Any]:
        """Returns current status, progress, and result (if completed) for a job."""
        if not isinstance(job_id, str) or not job_id.strip():
            raise ValueError("Missing mandatory 'job_id'")
        record = self._job_manager.get_job(job_id)
        if record is None:
            raise KeyError(f"Job '{job_id}' not found")

        payload = record.to_dict()
        with self._lock:
            if job_id in self._job_modes:
                payload["mode"] = self._job_modes[job_id]
            hist = self._telemetry_history.get(job_id)
            payload["event_count"] = len(hist) if hist is not None else 0
        return payload

    def list_jobs(self) -> Dict[str, Any]:
        """Lists all known jobs managed by the underlying `AsyncJobManager`."""
        jobs = self._job_manager.list_jobs()
        with self._lock:
            for item in jobs:
                jid = item.get("job_id")
                if jid in self._job_modes:
                    item["mode"] = self._job_modes[jid]
                hist = self._telemetry_history.get(jid)
                item["event_count"] = len(hist) if hist is not None else 0
        return {
            "jobs": jobs,
            "count": len(jobs),
        }

    def cancel_job(self, job_id: str) -> Dict[str, Any]:
        """Requests cancellation of an active job."""
        if not isinstance(job_id, str) or not job_id.strip():
            raise ValueError("Missing mandatory 'job_id'")
        ok = self._job_manager.cancel_job(job_id)
        if not ok:
            raise KeyError(f"Job '{job_id}' not found")
        record = self._job_manager.get_job(job_id)
        status_val = record.status.value if record is not None else "cancelled"
        return {
            "job_id": job_id,
            "status": status_val,
            "cancelled": True,
        }

    def get_telemetry_history(
        self,
        job_id: str,
        since_index: int = 0,
    ) -> Dict[str, Any]:
        """Returns stored telemetry events for a given optimization job.

        Args:
            job_id: Target job identifier.
            since_index: Optional 0-based start offset for incremental reads.

        Returns:
            Dictionary with `job_id`, `status`, `events`, and `total_events`.
        """
        if not isinstance(job_id, str) or not job_id.strip():
            raise ValueError("Missing mandatory 'job_id'")
        record = self._job_manager.get_job(job_id)
        with self._lock:
            hist = self._telemetry_history.get(job_id)
            if record is None and hist is None:
                raise KeyError(f"Job '{job_id}' not found")
            all_events: List[Dict[str, Any]] = list(hist) if hist is not None else []

        start = max(0, int(since_index))
        return {
            "job_id": job_id,
            "status": record.status.value if record is not None else "unknown",
            "events": all_events[start:],
            "total_events": len(all_events),
        }
