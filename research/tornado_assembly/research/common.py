"""Shared constants and helpers for the tornado-assembly research package.

All physical anchors come from the repository's committed protocols
(``lab/pi_needles.py``, ``lab/solver.py``, ``lab/data/stage6_r2_seed.json``).
The structural model is written first in dimensionless / golden-ratio form;
the Moore-2013 anchors below only provide the physical scale for the
comparison section.  No empirical value is used to tune the structural model.
"""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path
from typing import Any, Iterable

import numpy as np

# --------------------------------------------------------------- exact ratios
PHI = (1.0 + math.sqrt(5.0)) / 2.0
B_CONST = 1.0 / (4.0 * math.pi + 2.0 * math.sqrt(3.0))

# ------------------------------------------------------- committed lab gauge
PI_A = math.pi / 1200.0
PI_L = math.pi / 30.0
ASPECT = PI_L / PI_A  # 40 exactly
COLLAR = 1200
N_STATIONS = 30
N_THETA = 4
GOLDEN_COLLAR_STEP = round(COLLAR / (PHI * PHI))  # 458
TRUNK_HEIGHT_STAR = math.pi  # H = pi R_c, so N_z = 30 exactly

# ------------------------------------------- committed Moore-2013 scale anchors
COUPLET_SEPARATION_M = 107.3723262340948
R_CORE = COUPLET_SEPARATION_M / 2.0
AZIMUTHAL_SHEAR_S1 = 0.43307248367349316
V_MAX = AZIMUTHAL_SHEAR_S1 * R_CORE  # 23.25 m/s exactly
R_FUNNEL = PHI * R_CORE  # exact golden-ratio attractor radius
H_TRUNK = TRUNK_HEIGHT_STAR * R_CORE
DURATION_S = 2340.0
STORM_SPEED_MS = 9.52539076923077
STORM_EAST_MS = 9.107894022311257
STORM_NORTH_MS = 2.7891460673284247
SURFACE_STORM_RELATIVE_WIND_MS = math.hypot(-10.339166538283665, 0.5937473675008453)
# Declared strong-tornado inflow closure for the meridional funnel circulation.
# It is a design parameter of the structural model, not an empirical fit.
U_IN_DESIGN = 20.0  # m/s maximum ground-level radial inflow (violent-tornado closure)
STREAM_WIDTH_M = 25.0  # radial width of the annular streamfunction envelope

# ----------------------------------------------------------- physical constants
RHO_REF = 1.15  # kg m^-3 declared reference density (lab/pi_needles.py)
RHO_WATER = 1000.0
G = 9.80665
CP_AIR = 1004.5
R_DRY = 287.05
T_REF = 300.55  # K, committed 18Z Norman sounding surface temperature (27.4 C)
P_SURF = 96600.0  # Pa, committed 18Z Norman sounding surface pressure (966 hPa)
MU_AIR = 1.81e-5  # Pa s
PRANDTL = 0.71
FIBONACCI = (13.0, 13.0, 21.0, 21.0)

ROOT = Path(__file__).resolve().parents[1]
REPO_ROOT = ROOT.parents[1]
DATA_DIR = ROOT / "data"
PLOTS_DIR = ROOT / "plots"


def ensure_dirs() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    PLOTS_DIR.mkdir(parents=True, exist_ok=True)


# ------------------------------------------------------------ vortex profiles
def v_theta(r: Any, v_max: float = V_MAX, r_core: float = R_CORE) -> np.ndarray:
    """Rankine tangential speed of the trunk (core r <= R_c, 1/r outside)."""
    r = np.asarray(r, dtype=float)
    r_safe = np.maximum(r, 1e-300)
    return np.where(r <= r_core, v_max * r / r_core, v_max * r_core / r_safe)


def circulation(v_max: float = V_MAX, r_core: float = R_CORE) -> float:
    return 2.0 * math.pi * r_core * v_max


def pressure_deficit(r: Any, rho: float = RHO_REF,
                     v_max: float = V_MAX, r_core: float = R_CORE) -> np.ndarray:
    """Cyclostrophic deficit ``p_inf - p(r)`` (positive inside the vortex).

    ``dp/dr = rho * V_theta^2 / r`` integrated from infinity with the Rankine
    profile: inside core ``rho V^2 (1 - r^2/(2 R_c^2))``; outside
    ``0.5 rho V^2 (R_c/r)^2``.
    """
    r = np.asarray(r, dtype=float)
    r_safe = np.maximum(r, 1e-12 * r_core)
    inner = rho * v_max ** 2 * (1.0 - r ** 2 / (2.0 * r_core ** 2))
    outer = 0.5 * rho * v_max ** 2 * (r_core / r_safe) ** 2
    return np.where(r <= r_core, inner, outer)


def _annulus_profile(r: np.ndarray, width: float = STREAM_WIDTH_M) -> np.ndarray:
    """``g(r) = (r - R_c)^2 exp(-(r - R_f)^2/(2 w^2))`` for r > R_c, else 0."""
    dr = np.maximum(r - R_CORE, 0.0)
    return dr * dr * np.exp(-((r - R_FUNNEL) ** 2) / (2.0 * width * width))


def _annulus_profile_derivative(r: np.ndarray, width: float = STREAM_WIDTH_M) -> np.ndarray:
    dr = np.maximum(r - R_CORE, 0.0)
    env = np.exp(-((r - R_FUNNEL) ** 2) / (2.0 * width * width))
    bracket = (r - R_CORE) * (3.0 * r - R_CORE) - (r * (r - R_FUNNEL) / (width * width)) * dr * dr
    return np.where(r > R_CORE, env * bracket, 0.0)


def radial_peak() -> tuple[float, float]:
    """Return ``(r_peak_m, g_peak)`` of the annular inflow envelope."""
    rr = np.linspace(R_CORE, 3.0 * R_FUNNEL, 20000)
    g = _annulus_profile(rr)
    i = int(np.argmax(g))
    return float(rr[i]), float(g[i])


def meridional_streamfunction(r: Any, z: Any, u_in_ground: float = U_IN_DESIGN,
                              l_scale: float | None = None,
                              height: float = H_TRUNK) -> np.ndarray:
    """Streamfunction of the incompressible annular funnel circulation.

    ``psi = A r (r - R_c)^2 exp(-(r - R_f)^2/(2 w^2)) sin(k z)`` with
    ``k = pi/(2H)`` and ``w = STREAM_WIDTH_M`` (``l_scale`` overrides ``w``).
    It is identically zero inside the core ``r <= R_c``, so the core is a
    separate rotating column and the meridional inflow/updraft lives in the
    annulus around it.  ``u_r = -(1/r) dpsi/dz`` and ``u_z = (1/r) dpsi/dr``
    give ``div u = 0`` identically.  The amplitude is normalised so the
    maximum ground-level radial inflow equals ``u_in_ground``.
    """
    width = STREAM_WIDTH_M if l_scale is None else float(l_scale)
    k = math.pi / (2.0 * height)
    _rp, g_peak = radial_peak()
    amp = float(u_in_ground) / (k * g_peak)
    r = np.asarray(r, dtype=float)
    z = np.asarray(z, dtype=float)
    return amp * r * _annulus_profile(r, width) * np.sin(k * z)


def meridional_velocity(r: Any, z: Any, u_in_ground: float = U_IN_DESIGN,
                        l_scale: float | None = None,
                        height: float = H_TRUNK) -> tuple[np.ndarray, np.ndarray]:
    """Return ``(u_r, u_z)`` in m/s for the analytic annular funnel circulation."""
    width = STREAM_WIDTH_M if l_scale is None else float(l_scale)
    k = math.pi / (2.0 * height)
    _rp, g_peak = radial_peak()
    amp = float(u_in_ground) / (k * g_peak)
    r = np.asarray(r, dtype=float)
    z = np.asarray(z, dtype=float)
    g = _annulus_profile(r, width)
    hprime = _annulus_profile_derivative(r, width)
    u_r = -amp * k * g * np.cos(k * z)
    u_z = np.where(r > 0.0, amp * hprime / np.maximum(r, 1e-300) * np.sin(k * z), 0.0)
    return u_r, u_z


# ------------------------------------------------------- phi-attractor geometry
def phi_attractor_geometry(r_core: float = R_CORE) -> dict[str, Any]:
    """Exact phi-attractor four-vortex geometry (lab/solver.py convention).

    The outer pair sits on the golden-ratio radius ``R1 = phi R_c`` and the
    inner pair on the core radius ``R2 = R_c``, so ``R1/R2 = phi`` exactly.
    Circulations are the symmetric Fibonacci row (13, 13, 21, 21).
    """
    r1 = PHI * r_core
    r2 = r_core
    h = r1
    axes = np.array(
        [[0.16, 0.0, 1.0], [-0.16, 0.0, 1.0], [0.0, 0.16, 1.0], [0.0, -0.16, 1.0]],
        dtype=float,
    )
    axes /= np.linalg.norm(axes, axis=1)[:, None]
    return {
        "r1": r1,
        "r2": r2,
        "R1_over_R2": r1 / r2,
        "phi": PHI,
        "exact_ratio_error": abs(r1 / r2 - PHI),
        "centers": np.array(
            [
                [r1, 0.0, -h],
                [-r1, 0.0, h],
                [0.0, r2, -h],
                [0.0, -r2, h],
            ],
            dtype=float,
        ),
        "axes": axes,
        "circulations": list(FIBONACCI),
        "circulation_sum": float(sum(FIBONACCI)),
        "branch_height_h": h,
    }


def needle_station_angles(n_theta: int = N_THETA, n_stations: int = N_STATIONS) -> np.ndarray:
    """Azimuths of needles on the golden-step collar (shape: stations x arms)."""
    step = 2.0 * math.pi * GOLDEN_COLLAR_STEP / COLLAR
    station = step * np.arange(n_stations, dtype=float)
    arm = 2.0 * math.pi * np.arange(n_theta, dtype=float) / n_theta
    return station[:, None] + arm[None, :]


# ---------------------------------------------------------------- IO helpers
def _jsonable(value: Any) -> Any:
    if isinstance(value, dict):
        return {str(k): _jsonable(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_jsonable(v) for v in value]
    if isinstance(value, np.ndarray):
        return _jsonable(value.tolist())
    if isinstance(value, (np.floating, np.integer)):
        return _jsonable(value.item())
    if isinstance(value, float):
        if not math.isfinite(value):
            return None
        return value
    if isinstance(value, (np.bool_,)):
        return bool(value)
    return value


def write_json(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps(_jsonable(payload), indent=2, ensure_ascii=False, allow_nan=False) + "\n",
        encoding="utf-8",
    )


def write_csv(path: Path, rows: Iterable[dict[str, Any]], fieldnames: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    rows = list(rows)
    if fieldnames is None:
        fieldnames = list(rows[0].keys()) if rows else []
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: _jsonable(v) for k, v in row.items()})
