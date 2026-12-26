#!/usr/bin/env python3
"""Zero-framework HTTP server for the unified Phi-Gyre Tornado Lab.

Only NumPy is required.  The browser talks to same-origin relative URLs, so the
app works both locally and behind the Arena live-preview proxy.

One API, four physics branches.  ``/api/reset`` accepts a
``branch`` selector with the values ``ns`` (pseudo-spectral incompressible
Navier-Stokes with the Phase-Gyre control), ``boussinesq`` (buoyancy
extension), ``compressible`` (periodic conservative ideal gas) and
``atmospheric_fv`` (SI finite-volume prototype with the observed-sounding
option).  The branch choice is stateful: subsequent ``/api/step``,
``/api/state`` and export routes operate on the selected branch.
"""
from __future__ import annotations

import argparse
import json
import math
import mimetypes
import threading
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import urlparse

import numpy as np

ROOT = Path(__file__).resolve().parent
STATIC = ROOT / "static"
# folder layout: sibling modules live in tasks/<name>/<name>.py
import sys as _sys
from pathlib import Path as _Path
for _sib in sorted(_Path(__file__).resolve().parent.parent.glob("*/")):
    if (_sib / (_sib.name + ".py")).is_file() and str(_sib) not in _sys.path:
        _sys.path.append(str(_sib))

from solver import FIBONACCI, PHI, THETA_B, TornadoSimulation  # noqa: E402
from boussinesq import DEFAULT_BUOYANCY_CONFIG, BoussinesqTornadoSimulation  # noqa: E402
from compressible import DEFAULT_COMPRESSIBLE_CONFIG, CompressibleTornadoSimulation  # noqa: E402
from atmospheric_fv import DEFAULT_ATMOSPHERE, AtmosphericFiniteVolume  # noqa: E402

# Max-physics lane: the moist/storm-relative extension of the SI branch.
from moisture import MoistAtmosphericFiniteVolume, MOIST_DEFAULTS  # noqa: E402

BRANCHES = ("ns", "boussinesq", "compressible", "atmospheric_fv")
# Server-side resource caps for the heavier branches (the API is interactive).
ATMOSPHERIC_MAX_CELLS = 48 ** 3
ATMOSPHERIC_MAX_STEPS_PER_REQUEST = 5
SPECTRAL_STEPS_PER_REQUEST = 30
SPECTRAL_GRIDS = (8, 16, 24, 32)

# Extra keys accepted by the atmospheric branch on top of DEFAULT_ATMOSPHERE.
MOIST_CONFIG_KEYS = set(MOIST_DEFAULTS)
SOUNDING_CSV = ROOT.parent.parent / "empirical" / "data" / "curated" / "moore_soundings.csv"
SOUNDING_UTC = ("2013-05-20T12:00:00Z", "2013-05-20T18:00:00Z")

FIBONACCI_BLOCK = {
    "values": list(FIBONACCI),
    "ratios": [FIBONACCI[i + 1] / FIBONACCI[i] for i in range(len(FIBONACCI) - 1)],
    "layer_ratio_G2_over_G1": FIBONACCI[2] / FIBONACCI[0],
    "monograph_rho_R1_over_R2": PHI,
    "phi": PHI,
    "theta_b_deg": math.degrees(THETA_B),
}


def _rounded(array) -> list:
    return np.round(np.asarray(array, dtype=float), 6).tolist()


_RADAR_CACHE = None


def _radar_reference_dict() -> dict:
    """Committed KTLX volume times for the R2 time alignment (cached)."""
    global _RADAR_CACHE
    if _RADAR_CACHE is None:
        from radar_reference import load_radar_volume
        volume = load_radar_volume()
        _RADAR_CACHE = {"volume_start_utc": str(volume["volume_start_utc"]),
                        "volume_end_utc": str(volume["volume_end_utc"])}
    return _RADAR_CACHE


def moore_preset(grid: int = 24) -> dict:
    """The R2 coupled Moore configuration fragment for the browser preset.

    Same code path as the pipeline task `r2_r3`: SPC/NCEI timing, frame
    velocity, radar-bounded seed scale, observed sounding, moisture and
    storm-relative wind all come from the committed records.
    """
    from moving_frame import (
        build_seed_config,
        frame_velocity_vector,
        load_committed_couplets,
        load_track_timing,
        radar_bound_velocity_scale,
        time_alignment,
    )
    from moving_frame import moore_coriolis_f_s1
    grid = min(max(int(grid), 8), 48)
    timing = load_track_timing()
    couplet = load_committed_couplets()["observed_reference"]["tornado_couplets_track_anchored"]
    alignment = time_alignment(timing, _radar_reference_dict())
    frame = frame_velocity_vector(timing)
    bound = radar_bound_velocity_scale(couplet)
    config = build_seed_config(timing, alignment, frame, couplet, bound,
                               SOUNDING_CSV, SOUNDING_UTC[0], moore_coriolis_f_s1(),
                               grid=grid)
    return {
        "config": config,
        "frame_velocity": frame,
        "velocity_bound": bound,
        "time_alignment": alignment,
        "track": {k: timing[k] for k in ("start_utc", "end_utc", "duration_s",
                                         "survey_speed_spc_ms", "track_bearing_deg")},
    }


class UnifiedLab:
    """Branch-selectable simulation state shared by the HTTP API and tests."""

    def __init__(self):
        self.branch = "ns"
        self.ns = TornadoSimulation()
        self.sim = None

    # ------------------------------------------------------------------ reset
    def reset(self, config: dict | None = None, branch: str | None = None) -> dict:
        config = dict(config or {})
        if branch is None:
            branch = config.pop("branch", self.branch)
        else:
            config.pop("branch", None)  # flat payloads may repeat the selector
        branch = str(branch)
        if branch not in BRANCHES:
            raise ValueError(f"unknown branch {branch!r}; choose one of {list(BRANCHES)}")
        self.branch = branch
        if branch == "ns":
            self.ns.reset(config)
            self.sim = None
        elif branch == "boussinesq":
            cfg = self._filter_config(config, set(DEFAULT_BUOYANCY_CONFIG))
            cfg["grid"] = int(cfg.get("grid", DEFAULT_BUOYANCY_CONFIG["grid"]))
            if cfg["grid"] not in SPECTRAL_GRIDS:
                raise ValueError(f"boussinesq grid must be one of {list(SPECTRAL_GRIDS)}")
            cfg["steps"] = 0
            self.sim = BoussinesqTornadoSimulation(cfg)
        elif branch == "compressible":
            cfg = self._filter_config(config, set(DEFAULT_COMPRESSIBLE_CONFIG))
            cfg["grid"] = int(cfg.get("grid", DEFAULT_COMPRESSIBLE_CONFIG["grid"]))
            if cfg["grid"] not in SPECTRAL_GRIDS:
                raise ValueError(f"compressible grid must be one of {list(SPECTRAL_GRIDS)}")
            cfg["steps"] = 0
            self.sim = CompressibleTornadoSimulation(cfg)
        else:
            moist_keys = {k: config[k] for k in MOIST_CONFIG_KEYS if k in config}
            cfg = self._filter_config(config, set(DEFAULT_ATMOSPHERE) | MOIST_CONFIG_KEYS | {"grid"})
            # The UI's single "grid" control maps onto the cubic atmospheric mesh.
            if "grid" in config and not any(k in config for k in ("nx", "ny", "nz")):
                try:
                    g = min(max(int(config["grid"]), 8), 48)
                except (TypeError, ValueError):
                    g = 16
                cfg.setdefault("nx", g); cfg.setdefault("ny", g); cfg.setdefault("nz", g)
            for key in ("nx", "ny", "nz"):
                cfg[key] = int(cfg.get(key, DEFAULT_ATMOSPHERE[key]))
                cfg[key] = min(max(cfg[key], 8), 48)
            if cfg["nx"] * cfg["ny"] * cfg["nz"] > ATMOSPHERIC_MAX_CELLS:
                raise ValueError("server atmospheric branch is limited to 48^3 cells")
            if moist_keys:
                self.sim = MoistAtmosphericFiniteVolume(cfg)
            else:
                self.sim = AtmosphericFiniteVolume(cfg)
        return self.state()

    @staticmethod
    def _filter_config(config: dict, allowed: set) -> dict:
        unknown = sorted(set(config) - allowed - {"branch"})
        if unknown:
            raise ValueError(f"unknown configuration keys for this branch: {unknown}")
        return {k: v for k, v in config.items() if k in allowed}

    # ------------------------------------------------------------------- step
    def step(self, steps: int = 1) -> dict:
        steps = max(int(steps), 1)
        if self.branch == "ns":
            self.ns.step(steps)
        elif self.branch == "boussinesq":
            self.sim.step(min(steps, SPECTRAL_STEPS_PER_REQUEST))
        elif self.branch == "compressible":
            self.sim.step(min(steps, SPECTRAL_STEPS_PER_REQUEST))
        else:
            for _ in range(min(steps, ATMOSPHERIC_MAX_STEPS_PER_REQUEST)):
                self.sim.step_once()
        return self.state()

    # ------------------------------------------------------------------ state
    def _aliases(self, record: dict) -> dict:
        """Branch-agnostic aliases for the shared UI readouts and charts.

        The alias maps each branch's own quantity names onto the same
        physical invariants (kinetic energy, enstrophy, peak vorticity,
        dissipation, divergence); the original branch-specific record is
        preserved alongside, so no information is lost or renamed away.
        """
        out: dict = {}
        if self.branch == "boussinesq":
            out = {
                "time": record.get("time"),
                "energy": record.get("kinetic_energy"),
                "enstrophy": record.get("enstrophy"),
                "vorticity_max": record.get("vorticity_max"),
                "dissipation": (record.get("viscous_dissipation", 0.0)
                                + record.get("sgs_kinetic_dissipation", 0.0)),
                "divergence_max": record.get("divergence_max"),
            }
        elif self.branch == "compressible":
            out = {
                "time": record.get("time"),
                "energy": record.get("kinetic_energy"),
                "enstrophy": record.get("enstrophy"),
                "vorticity_max": record.get("vorticity_max"),
                "dissipation": record.get("viscous_dissipation"),
                "divergence_max": record.get("divergence_rms"),
            }
        elif self.branch == "atmospheric_fv":
            out = {
                "time": record.get("time_s"),
                "energy": record.get("kinetic_energy_density_j_m3"),
                "enstrophy": record.get("enstrophy_s2"),
                "vorticity_max": record.get("vorticity_max_s1"),
                "dissipation": (record.get("viscous_dissipation_w_m3", 0.0)
                                + record.get("sgs_dissipation_w_m3", 0.0)),
                "divergence_max": record.get("divergence_rms_s1"),
                # SI readouts (populated by the moist extension when enabled).
                "speed_max_ms": record.get("speed_max_ms"),
                "surface_mixing_ratio_g_kg": record.get("surface_mixing_ratio_g_kg"),
                "column_water_vapour_kg_m2": record.get("column_water_vapour_kg_m2"),
                "relative_humidity_surface_percent": record.get("relative_humidity_surface_percent"),
            }
            return out
        return out

    def _fields(self) -> dict:
        if self.branch == "boussinesq":
            sim = self.sim
            u = sim.grid.velocity(sim.u_hat)
            w = sim.grid.vorticity(sim.u_hat)
            wmag = np.sqrt(np.sum(w * w, axis=0))
            mid = sim.grid.n // 2
            stride = max(1, sim.grid.n // 12)
            return {
                "slice": _rounded(w[2, :, :, mid]),
                "volume": _rounded(wmag[::stride, ::stride, ::stride]),
                "speed_max": float(np.max(np.sqrt(np.sum(u * u, axis=0)))),
                "vorticity_max": float(np.max(wmag)),
                "quantity": "vertical vorticity (dimensionless)",
            }
        if self.branch == "compressible":
            sim = self.sim
            rho, u, p, T = sim.primitive()
            w = sim.grid.vorticity(sim.grid.fft(u))
            wmag = np.sqrt(np.sum(w * w, axis=0))
            mid = sim.grid.n // 2
            stride = max(1, sim.grid.n // 12)
            return {
                "slice": _rounded(w[2, :, :, mid]),
                "volume": _rounded(wmag[::stride, ::stride, ::stride]),
                "speed_max": float(np.max(np.sqrt(np.sum(u * u, axis=0)))),
                "vorticity_max": float(np.max(wmag)),
                "quantity": "vertical vorticity (dimensionless)",
            }
        sim = self.sim
        rho, u, p, T = sim.primitive()
        nx, ny, nz = int(sim.config["nx"]), int(sim.config["ny"]), int(sim.config["nz"])
        wx = np.gradient(u[2], sim.dy, axis=1, edge_order=2) - np.gradient(u[1], sim.dz, axis=2, edge_order=2)
        wy = np.gradient(u[0], sim.dz, axis=2, edge_order=2) - np.gradient(u[2], sim.dx, axis=0, edge_order=2)
        wz = np.gradient(u[1], sim.dx, axis=0, edge_order=2) - np.gradient(u[0], sim.dy, axis=1, edge_order=2)
        wmag = np.sqrt(wx * wx + wy * wy + wz * wz)
        mid = nz // 2
        stride_x = max(1, nx // 12); stride_z = max(1, nz // 12)
        speed = np.sqrt(u[0] * u[0] + u[1] * u[1] + u[2] * u[2])
        fields = {
            "slice": _rounded(wz[:, :, mid]),
            "volume": _rounded(wmag[::stride_x, ::stride_x, ::stride_z]),
            "speed_max": float(np.max(speed)),
            "vorticity_max": float(np.max(wmag)),
            "quantity": "vertical vorticity (s^-1), mid-height slice",
            # Extra SI slices for the browser selector (SI units).
            "slices": {
                "wz": {"data": _rounded(wz[:, :, mid]), "label": "omega_z, mid-height (s^-1)"},
                "speed": {"data": _rounded(speed[:, :, mid]), "label": "wind speed, mid-height (m/s)"},
                "w": {"data": _rounded(u[2][:, :, mid]), "label": "vertical velocity, mid-height (m/s)"},
            },
        }
        if getattr(sim, "moisture_enabled", False):
            fields["slices"]["qv"] = {
                "data": _rounded(sim.w_v[:, :, 0] / rho[:, :, 0] * 1000.0),
                "label": "water vapour, first level (g/kg)",
            }
        return fields

    def _scheme(self) -> dict:
        if self.branch == "ns":
            scheme = dict(self.ns.state()["scheme"])
        elif self.branch == "boussinesq":
            scheme = {"name": "pseudo-spectral Boussinesq (buoyancy + background N^2)",
                      "grid": f"{self.sim.grid.n}^3", "time_integrator": "Heun RK2",
                      "dealiasing": "2/3", "projection": "Leray",
                      "gyre": "B_theta control lives in the ns branch"}
        elif self.branch == "compressible":
            scheme = {"name": "conservative compressible ideal gas (pseudo-spectral, periodic)",
                      "grid": f"{self.sim.grid.n}^3", "time_integrator": "Heun RK2",
                      "dealiasing": "2/3", "projection": "n/a (compressible)",
                      "gyre": "phi-seed initial condition"}
        else:
            sim = self.sim
            scheme = {"name": "SI finite-volume compressible ideal gas (shear-aware Rusanov)",
                      "grid": f"{int(sim.config['nx'])}x{int(sim.config['ny'])}x{int(sim.config['nz'])}",
                      "time_integrator": "Heun RK2",
                      "dealiasing": "finite volume", "projection": "n/a",
                      "gyre": "phi-seed interpolated from the Boussinesq field"}
        scheme["units"] = "SI" if self.branch == "atmospheric_fv" else "dimensionless"
        return scheme

    def state(self) -> dict:
        if self.branch == "ns":
            state = self.ns.state()
            state["branch"] = "ns"
            state["scheme"].setdefault("units", "dimensionless")
            return state
        sim = self.sim
        history = sim.history[-300:]
        record = sim.history[-1] if sim.history else {}
        # Alias the branch's own metric names onto the shared invariant keys so
        # the browser time series draws real curves for every physics branch.
        # _aliases already carries the branch's own time key (time / time_s).
        history = [dict(item, **self._aliases(item)) for item in history]
        return {
            "branch": self.branch,
            "config": dict(sim.config),
            "metrics": {**record, **self._aliases(record), "step": max(len(sim.history) - 1, 0)},
            "history": history,
            "particles": [],
            "fields": self._fields(),
            "geometry": {},
            "fibonacci": FIBONACCI_BLOCK,
            "scheme": self._scheme(),
        }

    def history_csv(self) -> str:
        import csv as _csv
        import io as _io
        if self.branch == "ns":
            return self.ns.history_csv()
        history = self.sim.history
        if not history:
            return ""
        # Later records can carry extra keys (e.g. dt_s, cfl_estimate); use the
        # union of all field names across the retained history.
        fieldnames: list = []
        for item in history:
            for key in item.keys():
                if key not in fieldnames:
                    fieldnames.append(key)
        output = _io.StringIO()
        writer = _csv.DictWriter(output, fieldnames=fieldnames, restval="")
        writer.writeheader()
        writer.writerows(history)
        return output.getvalue()

    def export_dict(self) -> dict:
        if self.branch == "ns":
            payload = self.ns.export_dict()
        else:
            payload = self.sim.export_dict()
        payload["branch"] = self.branch
        return payload


LAB = UnifiedLab()
LAB_LOCK = threading.RLock()


class Handler(BaseHTTPRequestHandler):
    server_version = "PhiGyreTornadoLab/2.0"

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
                self._json({"ok": True, "solver": "numpy-unified",
                            "branch": LAB.branch, "branches": list(BRANCHES)})
                return
            if path == "/api/preset/moore":
                query = urlparse(self.path).query
                from urllib.parse import parse_qs
                qs = parse_qs(query)
                grid = int(qs.get("grid", ["24"])[0])
                self._json(moore_preset(grid))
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
                    config = dict(body.get("config", body))
                    branch = body.get("branch") or config.get("branch")
                    self._json(LAB.reset(config, branch=branch))
                    return
                if path == "/api/step":
                    self._json(LAB.step(int(body.get("steps", 1))))
                    return
                if path == "/api/run":
                    config = dict(body.get("config", {}))
                    branch = body.get("branch") or config.get("branch")
                    steps = int(body.get("steps", 100))
                    LAB.reset(config, branch=branch)
                    self._json(LAB.step(steps))
                    return
            self._error("unknown API route", 404)
        except Exception as exc:
            self._error(str(exc), 400)


def main() -> None:
    parser = argparse.ArgumentParser(description="Phi-Gyre unified Tornado Lab")
    parser.add_argument("--host", default="0.0.0.0")
    parser.add_argument("--port", type=int, default=8000)
    parser.add_argument("--branch", default="ns", choices=BRANCHES)
    parser.add_argument("--grid", type=int, default=16, choices=SPECTRAL_GRIDS)
    args = parser.parse_args()
    if args.branch == "ns":
        LAB.reset({"grid": args.grid}, branch="ns")
    elif args.branch == "atmospheric_fv":
        LAB.reset({"nx": 16, "ny": 16, "nz": 16}, branch="atmospheric_fv")
    else:
        LAB.reset({"grid": args.grid}, branch=args.branch)
    server = ThreadingHTTPServer((args.host, args.port), Handler)
    print(f"Phi-Gyre unified Tornado Lab listening on http://{args.host}:{args.port} "
          f"(branch={LAB.branch})", flush=True)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        server.server_close()


if __name__ == "__main__":
    main()
