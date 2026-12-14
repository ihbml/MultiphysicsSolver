"""CLI entry point for the CFDSolver IPC server (`python -m backend.ipc`).

Supports both blocking stdio NDJSON mode (`--mode stdio`) and dual-transport
async TCP/HTTP/WebSocket mode (`--mode tcp`). All diagnostic logging is routed
exclusively to stderr to preserve stdout integrity in stdio mode.
"""

from __future__ import annotations

import argparse
import asyncio
import logging
import os
import signal
import sys
from typing import List, Optional

from .server import CfdIpcServer, serve_stdio
from .service import IPCService

logger = logging.getLogger("CFD_IPC.cli")


def build_arg_parser() -> argparse.ArgumentParser:
    """Constructs the CLI argument parser for `python -m backend.ipc`."""
    parser = argparse.ArgumentParser(
        prog="python -m backend.ipc",
        description="CFDSolver JSON-RPC 2.0 / NDJSON / WebSocket IPC server.",
    )
    parser.add_argument(
        "--mode",
        choices=("stdio", "tcp"),
        default="stdio",
        help="Transport mode: 'stdio' (NDJSON stdin/stdout) or 'tcp' (TCP/HTTP/WS).",
    )
    parser.add_argument(
        "--host",
        default="127.0.0.1",
        help="Bind host for --mode tcp (default: 127.0.0.1).",
    )
    parser.add_argument(
        "--port",
        type=int,
        default=8765,
        help="Bind port for --mode tcp (0 for ephemeral port; default: 8765).",
    )
    parser.add_argument(
        "--token-env",
        default="CFD_IPC_TOKEN",
        help=(
            "Environment variable name holding optional bearer auth token "
            "(default: CFD_IPC_TOKEN; unset/empty disables auth)."
        ),
    )
    return parser


async def _run_tcp_server(
    host: str,
    port: int,
    auth_token: Optional[str],
) -> None:
    service = IPCService()
    server = CfdIpcServer(
        service=service,
        host=host,
        port=port,
        auth_token=auth_token,
    )
    stop_event = asyncio.Event()

    loop = asyncio.get_running_loop()
    for sig in (signal.SIGINT, signal.SIGTERM):
        try:
            loop.add_signal_handler(sig, stop_event.set)
        except (NotImplementedError, RuntimeError):
            # Windows ProactorEventLoop does not implement add_signal_handler.
            pass

    await server.start()
    auth_state = "enabled" if auth_token else "disabled"
    print(
        f"[IPC-STDERR] CfdIpcServer listening on {server.host}:{server.port} "
        f"(auth={auth_state})",
        file=sys.stderr,
        flush=True,
    )
    try:
        await stop_event.wait()
    except asyncio.CancelledError:
        pass
    finally:
        await server.stop()


def main(argv: Optional[List[str]] = None) -> int:
    """Entry point for `python -m backend.ipc`."""
    parser = build_arg_parser()
    args = parser.parse_args(argv)

    if args.mode == "stdio":
        service = IPCService()
        serve_stdio(service)
        return 0

    token_env = args.token_env.strip() if args.token_env else ""
    auth_token = os.environ.get(token_env) if token_env else None
    if auth_token == "":
        auth_token = None

    try:
        asyncio.run(_run_tcp_server(args.host, args.port, auth_token))
    except KeyboardInterrupt:
        logger.info("CfdIpcServer interrupted; exiting cleanly")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
