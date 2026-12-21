#!/usr/bin/env python3
"""Zero-framework HTTP server for the Phi-Gyre Tornado Lab.

Only NumPy is required.  The browser talks to same-origin relative URLs, so the
app works both locally and behind the Arena live-preview proxy.
"""
from __future__ import annotations

import argparse
import json
import mimetypes
import threading
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import urlparse

from solver import TornadoSimulation

ROOT = Path(__file__).resolve().parent
STATIC = ROOT / "static"
LAB = TornadoSimulation()
LAB_LOCK = threading.RLock()


class Handler(BaseHTTPRequestHandler):
    server_version = "PhiGyreTornadoLab/1.0"

    def log_message(self, fmt: str, *args) -> None:
        # Keep the preview log useful without logging every animation request.
        if self.path.startswith("/api/step"):
            return
        super().log_message(fmt, *args)

    def _send_bytes(self, data: bytes, content_type: str, status: int = 200, headers=None) -> None:
        self.send_response(status)
        self.send_header("Content-Type", content_type)
        self.send_header("Content-Length", str(len(data)))
        self.send_header("Cache-Control", "no-store")
        self.send_header("Access-Control-Allow-Origin", "*")
        if headers:
            for key, value in headers.items():
                self.send_header(key, value)
        self.end_headers()
        self.wfile.write(data)

    def _json(self, value, status: int = 200) -> None:
        data = json.dumps(value, ensure_ascii=False, allow_nan=False).encode("utf-8")
        self._send_bytes(data, "application/json; charset=utf-8", status)

    def _error(self, message: str, status: int = 400) -> None:
        self._json({"error": message}, status)

    def _body(self) -> dict:
        length = int(self.headers.get("Content-Length", "0"))
        if length <= 0:
            return {}
        raw = self.rfile.read(length)
        try:
            value = json.loads(raw.decode("utf-8"))
        except Exception as exc:
            raise ValueError(f"invalid JSON body: {exc}") from exc
        if not isinstance(value, dict):
            raise ValueError("JSON body must be an object")
        return value

    def _static(self, path: str) -> None:
        if path in ("", "/"):
            path = "/index.html"
        if path.startswith("/static/"):
            path = path[len("/static") :]
        candidate = (STATIC / path.lstrip("/")).resolve()
        try:
            candidate.relative_to(STATIC.resolve())
        except ValueError:
            self._error("not found", 404)
            return
        if not candidate.is_file():
            self._error("not found", 404)
            return
        content_type = mimetypes.guess_type(str(candidate))[0] or "application/octet-stream"
        if content_type.startswith("text/") or content_type in ("application/javascript", "application/json"):
            content_type += "; charset=utf-8"
        self._send_bytes(candidate.read_bytes(), content_type)

    def do_OPTIONS(self) -> None:
        self.send_response(204)
        self.send_header("Access-Control-Allow-Origin", "*")
        self.send_header("Access-Control-Allow-Headers", "Content-Type")
        self.send_header("Access-Control-Allow-Methods", "GET, POST, OPTIONS")
        self.end_headers()

    def do_GET(self) -> None:
        path = urlparse(self.path).path
        try:
            if path == "/api/health":
                self._json({"ok": True, "solver": "numpy-pseudo-spectral"})
                return
            if path == "/api/state":
                with LAB_LOCK:
                    self._json(LAB.state())
                return
            if path == "/api/export.csv":
                with LAB_LOCK:
                    data = LAB.history_csv()
                self._send_bytes(
                    data.encode("utf-8"),
                    "text/csv; charset=utf-8",
                    headers={"Content-Disposition": "attachment; filename=phi_gyre_history.csv"},
                )
                return
            if path == "/api/export.json":
                with LAB_LOCK:
                    data = LAB.export_dict()
                self._json(data)
                return
            if path.startswith("/api/"):
                self._error("unknown API route", 404)
                return
            self._static(path)
        except Exception as exc:
            self._error(str(exc), 500)

    def do_POST(self) -> None:
        path = urlparse(self.path).path
        try:
            body = self._body()
            with LAB_LOCK:
                if path == "/api/reset" or path == "/api/config":
                    config = body.get("config", body)
                    self._json(LAB.reset(config))
                    return
                if path == "/api/step":
                    self._json(LAB.step(int(body.get("steps", 1))))
                    return
                if path == "/api/run":
                    config = body.get("config", {})
                    steps = int(body.get("steps", 100))
                    LAB.reset(config)
                    self._json(LAB.step(steps))
                    return
            self._error("unknown API route", 404)
        except Exception as exc:
            self._error(str(exc), 400)


def main() -> None:
    parser = argparse.ArgumentParser(description="Phi-Gyre Tornado Lab")
    parser.add_argument("--host", default="0.0.0.0")
    parser.add_argument("--port", type=int, default=8000)
    parser.add_argument("--grid", type=int, default=16, choices=(8, 16, 24, 32))
    args = parser.parse_args()
    LAB.reset({"grid": args.grid})
    server = ThreadingHTTPServer((args.host, args.port), Handler)
    print(f"Phi-Gyre Tornado Lab listening on http://{args.host}:{args.port}", flush=True)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        server.server_close()


if __name__ == "__main__":
    main()
