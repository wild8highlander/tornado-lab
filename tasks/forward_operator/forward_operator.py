"""Milestone R3: the radar forward operator and the comparability flips.

The observational half of the pair protocol (``unified/radar_reference.py``)
kept every model-observation pair ``comparable=false`` because the beam-geometry
sampling operator did not exist.  This module implements that operator using
only committed data and standard radar geometry, so both sides of each pair
become the same SI quantity on the same grid:

1. **Beam geometry** (standard NEXRAD 4/3-earth model):

       h = sqrt(r^2 + (ke*Re)^2 + 2 r ke Re sin(el)) - ke*Re,   ke = 4/3

   gate ground positions use the flat local metric at the radar latitude
   (the same convention the empirical layer uses for ranges <= 60 km);
   gate height is referred to the model ground by subtracting the Norman
   station elevation (345 m, read from the curated sounding CSV header).

2. **Radial projection**: the radar measures the beam-projected velocity

       v_r = u_east sin(az) cos(el) + u_north cos(az) cos(el) + w sin(el).

3. **Nyquist folding**: the curated volume is not dealiased, so the forward
   operator folds the model radial velocity into [-V_n, V_n) with the same
   per-ray Nyquist limits the observed gates carry:

       v_folded = ((v_r + V_n) mod 2 V_n) - V_n.

4. **Common-grid azimuthal shear**: the identical central-difference
   azimuthal stencil is applied to the observed and the forward-operated
   model polar velocity fields, giving two (720, 380) shear fields on the
   same grid.  The track-anchored couplet search reuses the committed
   ``radar_reference._pair_search`` operator verbatim on both sides.

The frame mapping is shared with ``unified/moving_frame.py``: geographic gate
offsets are transformed into the storm frame (along-track x, cross-track y)
with the same origin (the observed couplet midpoint) and bearing the seed
placement used, so the model and the radar live on one coordinate grid by
construction.

Pairs flip to ``comparable=true`` only where this operator actually makes
both sides the same quantity (P1, P2, P5); P3 stays false (the frame velocity
is an imposed configuration parameter, so comparing it with the SPC survey
speed would be circular) and P4 stays false (a damage-survey width is not a
velocity core radius; no damage forward model exists in the repository).
"""
from __future__ import annotations

import csv
import math
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np

# folder layout: sibling modules live in tasks/<name>/<name>.py
import sys as _sys
_TASKS = Path(__file__).resolve().parents[1]
_ROOT = _TASKS.parent          # repository root (lab/, app/, empirical/)
for _sib in sorted(_TASKS.glob("*/")):
    if (_sib / (_sib.name + ".py")).is_file() and str(_sib) not in _sys.path:
        _sys.path.append(str(_sib))

from radar_reference import (  # noqa: E402  (bootstrap above)
    M_PER_DEG_LAT,
    _pair_search,
    load_radar_volume,
    spc_track,
)
from moving_frame import frame_transform  # noqa: E402

KE_FACTOR = 4.0 / 3.0               # standard NEXRAD effective earth-radius factor
EARTH_RADIUS_M = 6371000.0


def _station_elevation_m(sounding_csv: Path) -> float:
    """Norman station elevation from the curated sounding CSV header row."""
    with Path(sounding_csv).open("r", encoding="utf-8", newline="") as fh:
        row = next(csv.DictReader(fh))
    return float(row["station_elevation_m"])


def beam_height_m(range_m: np.ndarray, elevation_deg: np.ndarray) -> np.ndarray:
    """Standard 4/3-earth radar beam height above the radar [m]."""
    ke_re = KE_FACTOR * EARTH_RADIUS_M
    r = np.asarray(range_m, dtype=float)[None, :]
    el = np.radians(np.asarray(elevation_deg, dtype=float))[:, None]
    return np.sqrt(r * r + ke_re * ke_re + 2.0 * r * ke_re * np.sin(el)) - ke_re


def sweep_gate_geometry(radar: Dict[str, Any], sweep: int, sounding_csv: Path) -> Dict[str, Any]:
    """Polar gate geometry of a curated sweep in model-referenced metres.

    Returns per-gate arrays of shape (720, 380): ground (east, north) offsets
    from the radar, and height above the model ground (radar site altitude
    minus the Norman station elevation, added to the 4/3-earth beam height).
    """
    az = radar[f"sweep{sweep}_azimuth_deg"]
    el = radar[f"sweep{sweep}_elevation_deg"]
    rng = radar["range_m"]
    radar_alt = float(radar["radar_altitude_m"][0])
    radar_lat = float(radar["radar_latitude"][0])
    radar_lon = float(radar["radar_longitude"][0])
    m_per_deg_lon = M_PER_DEG_LAT * math.cos(math.radians(radar_lat))
    ground_range = rng[None, :] * np.cos(np.radians(el))[:, None]
    east = ground_range * np.sin(np.radians(az))[:, None]
    north = ground_range * np.cos(np.radians(az))[:, None]
    height_agl = (beam_height_m(rng, el) + radar_alt - _station_elevation_m(sounding_csv))
    return {
        "sweep": sweep,
        "azimuth_deg": az,
        "elevation_deg": el,
        "range_m": rng,
        "east_m": east, "north_m": north, "height_agl_m": height_agl,
        "radar_lat": radar_lat, "radar_lon": radar_lon,
        "m_per_deg_lon": m_per_deg_lon,
        "station_elevation_m": _station_elevation_m(sounding_csv),
    }


def sample_trilinear(field: np.ndarray, x: np.ndarray, y: np.ndarray, z: np.ndarray,
                     px: np.ndarray, py: np.ndarray, pz: np.ndarray) -> np.ndarray:
    """NumPy-only trilinear interpolation of a (nx, ny, nz) field at points.

    Points outside the cell-center domain map to NaN (the forward operator
    masks them exactly like the radar's own invalid gates).  Cell-center
    coordinates are assumed strictly increasing and uniform.
    """
    nx, ny, nz = field.shape
    px = np.asarray(px, dtype=float); py = np.asarray(py, dtype=float); pz = np.asarray(pz, dtype=float)
    inside = ((px >= x[0]) & (px <= x[-1]) & (py >= y[0]) & (py <= y[-1]) & (pz >= z[0]) & (pz <= z[-1]))
    pxc = np.clip(px, x[0], x[-1]); pyc = np.clip(py, y[0], y[-1]); pzc = np.clip(pz, z[0], z[-1])
    fx = (pxc - x[0]) / (x[1] - x[0]); fy = (pyc - y[0]) / (y[1] - y[0]); fz = (pzc - z[0]) / (z[1] - z[0])
    i0 = np.clip(np.floor(fx).astype(int), 0, nx - 2); j0 = np.clip(np.floor(fy).astype(int), 0, ny - 2)
    k0 = np.clip(np.floor(fz).astype(int), 0, nz - 2)
    wx = fx - i0; wy = fy - j0; wz = fz - k0
    c000 = field[i0, j0, k0];     c100 = field[i0 + 1, j0, k0]
    c010 = field[i0, j0 + 1, k0]; c110 = field[i0 + 1, j0 + 1, k0]
    c001 = field[i0, j0, k0 + 1]; c101 = field[i0 + 1, j0, k0 + 1]
    c011 = field[i0, j0 + 1, k0 + 1]; c111 = field[i0 + 1, j0 + 1, k0 + 1]
    c00 = c000 * (1 - wx) + c100 * wx
    c10 = c010 * (1 - wx) + c110 * wx
    c01 = c001 * (1 - wx) + c101 * wx
    c11 = c011 * (1 - wx) + c111 * wx
    c0 = c00 * (1 - wy) + c10 * wy
    c1 = c01 * (1 - wy) + c11 * wy
    out = c0 * (1 - wz) + c1 * wz
    out = np.where(inside, out, np.nan)
    return out


def radial_velocity(u_east: np.ndarray, u_north: np.ndarray, w_up: np.ndarray,
                    az_deg: np.ndarray, el_deg: np.ndarray) -> np.ndarray:
    """Beam-projected radial velocity [m s^-1] (positive away from the radar)."""
    az = np.radians(np.asarray(az_deg, dtype=float))[:, None]
    el = np.radians(np.asarray(el_deg, dtype=float))[:, None]
    return (u_east * np.sin(az) * np.cos(el)
            + u_north * np.cos(az) * np.cos(el)
            + w_up * np.sin(el))


def nyquist_fold(v: np.ndarray, nyquist_m_s: np.ndarray) -> np.ndarray:
    """Fold radial velocities into [-V_n, V_n) per ray (no dealiasing)."""
    v_n = np.asarray(nyquist_m_s, dtype=float)[:, None]
    return ((v + v_n) % (2.0 * v_n)) - v_n


def polar_azimuthal_shear(v_polar: np.ndarray, az_deg: np.ndarray, range_m: np.ndarray) -> np.ndarray:
    """Common-grid azimuthal shear of a polar velocity field [s^-1].

    Central difference over neighbouring rays (wraparound in azimuth), scaled
    by the per-ray arc length range * d(az).  The SAME stencil is applied to
    the observed and the model fields, which is what makes the P1 comparison
    a common-grid one.  NaN propagates through invalid gates.
    """
    n_rays = v_polar.shape[0]
    az = np.asarray(az_deg, dtype=float)
    daz = np.empty(n_rays)
    for i in range(n_rays):
        prev = (i - 1) % n_rays
        nxt = (i + 1) % n_rays
        delta = az[nxt] - az[prev]
        if delta > 180.0:
            delta -= 360.0
        elif delta < -180.0:
            delta += 360.0
        daz[i] = math.radians(max(delta, 1e-6))
    arc = (np.asarray(range_m, dtype=float)[None, :]) * daz[:, None]
    v_prev = np.roll(v_polar, 1, axis=0)
    v_next = np.roll(v_polar, -1, axis=0)
    finite = np.isfinite(v_polar) & np.isfinite(v_prev) & np.isfinite(v_next)
    return np.where(finite, (v_next - v_prev) / np.maximum(arc, 1e-6), np.nan)


def _polar_strong_gates(v_polar: np.ndarray, az_deg: np.ndarray, range_m: np.ndarray,
                        max_range_m: float, min_speed_ms: float) -> Tuple[np.ndarray, np.ndarray]:
    """Valid strong gates of a polar field as (n, 2) radar-frame (east, north) + speeds."""
    rng = np.asarray(range_m, dtype=float)[None, :]
    azr = np.radians(np.asarray(az_deg, dtype=float))[:, None]
    east = rng * np.sin(azr)
    north = rng * np.cos(azr)
    valid = np.isfinite(v_polar) & (rng <= max_range_m) & (np.abs(v_polar) >= min_speed_ms)
    idx = np.argwhere(valid)
    if idx.shape[0] == 0:
        raise ValueError(f"no valid gates with |v| >= {min_speed_ms} m/s inside {max_range_m} m")
    xy = np.stack([east[idx[:, 0], idx[:, 1]], north[idx[:, 0], idx[:, 1]]], axis=1)
    return xy, v_polar[idx[:, 0], idx[:, 1]].astype(float)


def track_line_in_frame(track: Dict[str, Any], origin_deg: Dict[str, float],
                        radar: Dict[str, Any], bearing_deg: float) -> Tuple[np.ndarray, np.ndarray]:
    """SPC track start/end in storm-frame metres (via radar-frame flat metric)."""
    radar_lat = float(radar["radar_latitude"][0])
    radar_lon = float(radar["radar_longitude"][0])
    m_per_deg_lon = M_PER_DEG_LAT * math.cos(math.radians(radar_lat))
    origin_east = (origin_deg["longitude"] - radar_lon) * m_per_deg_lon
    origin_north = (origin_deg["latitude"] - radar_lat) * M_PER_DEG_LAT
    start_east = (track["start_lon"] - radar_lon) * m_per_deg_lon
    start_north = (track["start_lat"] - radar_lat) * M_PER_DEG_LAT
    end_east = (track["end_lon"] - radar_lon) * m_per_deg_lon
    end_north = (track["end_lat"] - radar_lat) * M_PER_DEG_LAT
    ax, ay = frame_transform(np.array([start_east]), np.array([start_north]), origin_east, origin_north, bearing_deg)
    bx, by = frame_transform(np.array([end_east]), np.array([end_north]), origin_east, origin_north, bearing_deg)
    return np.array([float(ax[0]), float(bx[0])]), np.array([float(ay[0]), float(by[0])])


def forward_operate_fields(fields: Dict[str, Any], radar: Dict[str, Any], sweep: int,
                           track: Dict[str, Any], origin_deg: Dict[str, float],
                           bearing_deg: float, sounding_csv: Path,
                           max_range_m: float = 60000.0) -> Dict[str, Any]:
    """Model SI fields -> the radar-observable polar quantities (the forward operator).

    ``fields`` is an ``export_fields`` NPZ dict (u east, v north, w up in the
    *storm frame*: x along-track, y cross-track).  The gate positions are
    mapped into the storm frame, the model velocity is rotated back to earth
    components, projected onto the beam, folded with the per-ray Nyquist
    limit, and sheared with the same polar stencil as the observed field.
    """
    x, y, z = fields["x"], fields["y"], fields["z"]
    u_frame, v_frame, w_up = fields["u"], fields["v"], fields["w"]
    geom = sweep_gate_geometry(radar, sweep, sounding_csv)

    # Radar-frame gate offsets -> storm-frame model coordinates.
    radar_lat = geom["radar_lat"]; radar_lon = geom["radar_lon"]
    gate_east_radar = geom["east_m"]; gate_north_radar = geom["north_m"]
    origin_east = (origin_deg["longitude"] - radar_lon) * geom["m_per_deg_lon"]
    origin_north = (origin_deg["latitude"] - radar_lat) * M_PER_DEG_LAT
    px, py = frame_transform(gate_east_radar, gate_north_radar, origin_east, origin_north, bearing_deg)
    pz = geom["height_agl_m"]

    u_g = sample_trilinear(u_frame, x, y, z, px, py, pz)
    v_g = sample_trilinear(v_frame, x, y, z, px, py, pz)
    w_g = sample_trilinear(w_up, x, y, z, px, py, pz)

    # Storm-frame components -> earth components (unit along-track (sin, cos),
    # unit cross-track-left (cos, -sin) of the track bearing).
    br = math.radians(bearing_deg)
    u_e = u_g * math.sin(br) + v_g * math.cos(br)
    v_n = u_g * math.cos(br) - v_g * math.sin(br)
    v_r_raw = radial_velocity(u_e, v_n, w_g, geom["azimuth_deg"], geom["elevation_deg"])
    nyq = radar[f"sweep{sweep}_nyquist_velocity_m_s"]
    v_r = nyquist_fold(v_r_raw, nyq)
    v_r = np.where(np.isfinite(v_r), v_r, np.nan)

    shear_model = polar_azimuthal_shear(v_r, geom["azimuth_deg"], geom["range_m"])

    # Track-anchored couplet on the forward-operated field (identical operator
    # to the observed side: strong gates within 3 km of the track segment,
    # coherent opposite-sign pair with separation <= 2.5 km).
    line_x, line_y = track_line_in_frame(track, origin_deg, radar, bearing_deg)
    xy_gate = np.stack([px.ravel(), py.ravel()], axis=1)
    v_gate = v_r.ravel()
    rng2d = np.broadcast_to(geom["range_m"][None, :], v_r.shape)
    finite = np.isfinite(v_gate) & (rng2d.ravel() <= max_range_m)
    xy_f = xy_gate[finite]; v_f = v_gate[finite]
    ab = np.array([line_x[1] - line_x[0], line_y[1] - line_y[0]])
    l2 = float(ab @ ab)
    t_param = np.clip(((xy_f - np.array([line_x[0], line_y[0]])) @ ab) / l2, 0.0, 1.0)
    proj = np.array([line_x[0], line_y[0]])[None, :] + t_param[:, None] * ab[None, :]
    dist = np.hypot(xy_f[:, 0] - proj[:, 0], xy_f[:, 1] - proj[:, 1])
    near = dist <= 3000.0
    strong = np.abs(v_f) >= 15.0
    couplet: Optional[Dict[str, Any]] = None
    if np.any(near & strong):
        try:
            couplet = _pair_search(xy_f[near], v_f[near], 2500.0)
            couplet["gates_used"] = int(np.count_nonzero(near & strong))
        except ValueError as exc:
            couplet = {"error": str(exc), "gates_used": int(np.count_nonzero(near & strong))}

    # Shear-footprint centroid in storm-frame metres (|shear| weighted).
    finite_shear = np.isfinite(shear_model)
    if np.any(finite_shear):
        weight = np.abs(np.nan_to_num(shear_model))
        total = float(np.sum(weight))
        cx = float(np.sum(px * weight) / total)
        cy = float(np.sum(py * weight) / total)
    else:
        cx = cy = float("nan")
    peak_shear = float(np.nanmax(np.abs(shear_model))) if np.any(finite_shear) else float("nan")
    peak_speed = float(np.nanmax(np.abs(v_r))) if np.any(np.isfinite(v_r)) else float("nan")

    return {
        "sweep": sweep,
        "valid_gates": int(np.count_nonzero(np.isfinite(v_r))),
        "max_range_m": max_range_m,
        "couplet": couplet,
        "peak_folded_gate_speed_ms": peak_speed,
        "peak_common_grid_shear_s1": peak_shear,
        "shear_footprint_centroid_frame_m": {"x_along": cx, "y_cross": cy},
        "track_line_frame_m": {"x": line_x.tolist(), "y": line_y.tolist()},
        "gate_height_range_m": [float(np.nanmin(pz)), float(np.nanmax(pz))],
        "fields": {"v_r_folded": v_r, "shear": shear_model},
        "operator": {
            "beam_height": "h = sqrt(r^2 + (ke Re)^2 + 2 r ke Re sin(el)) - ke Re, ke = 4/3",
            "radial_projection": "v_r = u sin(az) cos(el) + v cos(az) cos(el) + w sin(el)",
            "nyquist": "v_folded = ((v + Vn) mod 2Vn) - Vn, per-ray Vn; no dealiasing on either side",
            "shear": "central difference over neighbouring rays / (range * d(az)), wraparound in azimuth",
            "couplet": "radar_reference._pair_search verbatim: |v|>=15 m/s gates within 3 km of the "
                       "SPC track, coherent opposite-sign pair with separation <= 2.5 km",
        },
    }


def observed_common_grid(radar: Dict[str, Any], sweep: int) -> Dict[str, Any]:
    """Observed-side quantities computed with the same common-grid operators."""
    vel = radar[f"sweep{sweep}_velocity"].astype(float)
    invalid = radar[f"sweep{sweep}_velocity_mask"]
    vel = np.where(invalid | ~np.isfinite(vel), np.nan, vel)
    nyq = radar[f"sweep{sweep}_nyquist_velocity_m_s"]
    shear = polar_azimuthal_shear(vel, radar[f"sweep{sweep}_azimuth_deg"], radar["range_m"])
    finite = np.isfinite(vel)
    return {
        "peak_gate_speed_ms": float(np.nanmax(np.abs(vel))) if np.any(finite) else float("nan"),
        "peak_common_grid_shear_s1": float(np.nanmax(np.abs(shear))) if np.any(np.isfinite(shear)) else float("nan"),
        "fields": {"v_r": vel, "shear": shear},
    }


def comparability_pairs_v2(observed_committed: Dict[str, Any], observed_grid: Dict[str, Any],
                           model_forward: Dict[str, Any], model_dx_m: float,
                           case_id: str = "r3_moore_forward") -> Dict[str, Any]:
    """Per-pair protocol after the forward operator exists (ROADMAP R3).

    P1/P2/P5 flip to ``comparable=true``: the forward operator makes both
    sides the same SI quantity on the same polar grid.  P3/P4 stay false with
    the honest reasons (imposed frame velocity; no damage forward model).
    Every flipped pair carries ``forward_operator`` and ``protocol_reference``
    so the CI assertion (comparable=true must reference a committed protocol)
    can check it mechanically.
    """
    couplet_obs = observed_committed
    couplet_model = model_forward.get("couplet") or {}
    shear_model_centroid = model_forward["shear_footprint_centroid_frame_m"]
    centroid_offset_m = float("nan")
    if math.isfinite(shear_model_centroid["x_along"]):
        centroid_offset_m = math.hypot(shear_model_centroid["x_along"], shear_model_centroid["y_cross"])
    tolerance_m = max(1000.0, 4.0 * model_dx_m)
    pairs: List[Dict[str, Any]] = [
        {
            "pair_id": "P1_azimuthal_shear",
            "quantity": "track-anchored couplet gate-to-gate shear + common-grid peak shear",
            "units": "s^-1",
            "empirical_value": {
                "committed_couplet_shear_s1": couplet_obs["azimuthal_shear_s1"],
                "common_grid_peak_shear_s1": observed_grid["peak_common_grid_shear_s1"],
            },
            "model_value": {
                "forward_couplet_shear_s1": couplet_model.get("azimuthal_shear_s1"),
                "common_grid_peak_shear_s1": model_forward["peak_common_grid_shear_s1"],
            },
            "comparable": True,
            "forward_operator": "radar_reference._pair_search + polar_azimuthal_shear applied "
                                "identically to both sides (see forward_operate_fields.operator)",
            "protocol_reference": "empirical/data/curated/r3_comparison.json",
            "rationale": "both sides are now folded radial velocities on the same polar grid "
                         "sampled with the same beam geometry, Nyquist treatment and shear "
                         "stencil; residual differences are physical, not definitional",
        },
        {
            "pair_id": "P2_peak_gate_speed",
            "quantity": "peak folded gate radial speed",
            "units": "m s^-1",
            "empirical_value": observed_grid["peak_gate_speed_ms"],
            "model_value": model_forward["peak_folded_gate_speed_ms"],
            "comparable": True,
            "forward_operator": "beam geometry + radial projection + per-ray Nyquist folding",
            "protocol_reference": "empirical/data/curated/r3_comparison.json",
            "rationale": "the model value is now the same folded radial-velocity extremum the "
                         "radar reports; folded speeds remain an underestimate of true wind",
        },
        {
            "pair_id": "P3_translation_speed",
            "quantity": "vortex translation speed",
            "units": "m s^-1",
            "empirical_value": None,
            "model_value": None,
            "comparable": False,
            "rationale": "the moving frame (R2) imposes the SPC-timing frame velocity as a "
                         "configuration parameter; comparing it with the SPC survey speed "
                         "would be circular, so no model prediction of translation is claimed",
        },
        {
            "pair_id": "P4_core_width",
            "quantity": "peak-azimuthal-velocity radius vs survey core width",
            "units": "m",
            "empirical_value": None,
            "model_value": None,
            "comparable": False,
            "rationale": "the SPC width is a damage-survey width, not a velocity core radius; "
                         "no damage-to-wind forward model exists in this repository",
        },
        {
            "pair_id": "P5_anchor_position",
            "quantity": "forward-operated shear-footprint centroid vs the observed couplet anchor",
            "units": "m (storm-frame offset from the observed anchor)",
            "empirical_value": {"frame_origin_offset_m": 0.0,
                                "note": "the frame origin is the observed couplet midpoint"},
            "model_value": {"centroid_offset_m": centroid_offset_m,
                            "centroid_frame_m": shear_model_centroid},
            "tolerance_m": tolerance_m,
            "within_tolerance": bool(math.isfinite(centroid_offset_m) and centroid_offset_m <= tolerance_m),
            "comparable": True,
            "forward_operator": "gate positions mapped through the same storm-frame transform "
                                "as the seed; |shear|-weighted centroid on the common grid",
            "protocol_reference": "empirical/data/curated/r3_comparison.json",
            "rationale": "the model vortex is seeded at the observed anchor and must hold it; "
                         "the centroid offset after the run measures drift, not a seeded identity",
        },
    ]
    return {
        "case_id": case_id,
        "protocol": "docs/ROADMAP.md milestone R3; flips carry a documented forward operator "
                    "and written rationale (CONTRIBUTING.md rule 5)",
        "forward_operator_module": "lab/forward_operator.py",
        "model_grid_spacing_m": model_dx_m,
        "centroid_tolerance_m": tolerance_m,
        "pairs": pairs,
    }
