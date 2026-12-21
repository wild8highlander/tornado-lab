"""Observed radar/track reference quantities for the Moore 2013 case.

Everything here reads the committed ``empirical/`` products and derives SI
quantities on the radar's own polar geometry or the SPC track geometry.  No
model data are used, so this module is the observational half of the Stage-6
comparability protocol (docs/ROADMAP.md, milestone R3).

Physical caveats inherited from the empirical layer (empirical/README.md,
"Measurement and curation boundaries") and restated wherever they matter:

- radar radial velocity is beam-projected and Nyquist-folded; this sample
  does not dealias, so every speed near the Nyquist limit is flagged;
- sweep 0 has zero valid velocity gates in the curated volume, so velocity
  analysis uses sweep 1 (fixed angle 0.48 deg, 136,012 valid gates,
  range-gated to the analysis box);
- the curated NPZ stores Py-ART-style masks: ``*_mask`` True marks INVALID
  gates, and the data arrays carry NaN outside the valid region.
- the geographic anchor uses a flat local metric (meters per degree at the
  radar latitude), adequate for the <= 60 km ranges involved here.
"""
from __future__ import annotations

import csv
import math
from pathlib import Path
from typing import Any, Dict, List

import numpy as np

_REPO = Path(__file__).resolve().parents[2]
RADAR_NPZ = _REPO / "empirical" / "data" / "curated" / "ktlx_20130520_201643_low_sweeps.npz"
SPC_TRACK_CSV = _REPO / "empirical" / "data" / "curated" / "moore_spc_whole_track.csv"

MILES_TO_M = 1609.344
YARDS_TO_M = 0.9144
M_PER_DEG_LAT = 111320.0


def load_radar_volume(path: Path = RADAR_NPZ) -> Dict[str, Any]:
    """Load the curated KTLX volume NPZ into a plain dict of arrays/scalars."""
    with np.load(path, allow_pickle=False) as data:
        return {key: data[key] for key in data.files}


def _gate_xy(range_m: float, azimuth_deg: float) -> tuple[float, float]:
    """Local-metric (east, north) offsets of a polar gate from the radar."""
    a = math.radians(azimuth_deg)
    return range_m * math.sin(a), range_m * math.cos(a)


def observed_velocity_couplet(radar: Dict[str, Any], sweep: int = 1,
                              max_range_m: float = 60000.0,
                              window_m: float = 5000.0) -> Dict[str, Any]:
    """Locate the strongest inbound/outbound radial-velocity couplet on a sweep.

    The search is a plain extrema scan over valid gates inside the analysis
    range.  Velocities are used as stored (folded); the returned record
    flags whether either extremum sits at the per-ray Nyquist limit, which
    is the honest statement the empirical layer makes about this volume.
    """
    vel = radar[f"sweep{sweep}_velocity"]
    invalid = radar[f"sweep{sweep}_velocity_mask"]
    rng = radar["range_m"]
    az = radar[f"sweep{sweep}_azimuth_deg"]
    nyq = radar[f"sweep{sweep}_nyquist_velocity_m_s"]

    # Py-ART-style mask: True marks invalid gates; NaN outside the valid region.
    valid = (~invalid) & np.isfinite(vel) & (rng[None, :] <= max_range_m)
    if not np.any(valid):
        raise ValueError("no valid velocity gates inside the analysis range")
    v = np.where(valid, vel, np.nan)
    in_idx = np.unravel_index(int(np.nanargmin(v)), v.shape)
    out_idx = np.unravel_index(int(np.nanargmax(v)), v.shape)
    v_in = float(v[in_idx])
    v_out = float(v[out_idx])

    p_in = np.array(_gate_xy(rng[in_idx[1]], az[in_idx[0]]))
    p_out = np.array(_gate_xy(rng[out_idx[1]], az[out_idx[0]]))
    separation_m = float(np.hypot(*(p_out - p_in)))
    azimuthal_shear = (v_out - v_in) / max(separation_m, 1.0)

    folded = bool(
        abs(v_in) >= float(nyq[in_idx[0]]) - 0.5 or
        abs(v_out) >= float(nyq[out_idx[0]]) - 0.5
    )

    radar_lat = float(radar["radar_latitude"][0])
    radar_lon = float(radar["radar_longitude"][0])
    m_per_deg_lon = M_PER_DEG_LAT * math.cos(math.radians(radar_lat))
    mid = 0.5 * (p_in + p_out)
    anchor = {
        "latitude": radar_lat + mid[1] / M_PER_DEG_LAT,
        "longitude": radar_lon + mid[0] / m_per_deg_lon,
        "method": "flat local metric at the radar latitude",
    }
    return {
        "sweep": sweep,
        "volume_start_utc": str(radar["volume_start_utc"]),
        "inbound_speed_ms": v_in,
        "outbound_speed_ms": v_out,
        "inbound_gate": {"range_m": float(rng[in_idx[1]]), "azimuth_deg": float(az[in_idx[0]])},
        "outbound_gate": {"range_m": float(rng[out_idx[1]]), "azimuth_deg": float(az[out_idx[0]])},
        "separation_m": separation_m,
        "couplet_window_m": window_m,
        "coherent_couplet": bool(separation_m <= window_m),
        "azimuthal_shear_s1": azimuthal_shear,
        "nyquist_folded": folded,
        "nyquist_limit_ms": float(np.min(nyq)),
        "geographic_anchor": anchor,
        "caveats": [
            "radial velocity is beam-projected and Nyquist-folded; no dealiasing was applied",
            "extrema scan, not a vortex detection algorithm",
        ],
    }


def spc_track(path: Path = SPC_TRACK_CSV) -> Dict[str, Any]:
    """Read the committed SPC whole-track row and derive SI geometry.

    The SPC ``len`` column is statute miles and ``wid`` is yards; conversions
    are explicit.  The bearing uses the flat local metric at the track's mean
    latitude.
    """
    with path.open("r", encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))
    if not rows:
        raise ValueError(f"no track rows in {path}")
    row = rows[0]
    slat, slon = float(row["slat"]), float(row["slon"])
    elat, elon = float(row["elat"]), float(row["elon"])
    mean_lat = 0.5 * (slat + elat)
    dx = (elon - slon) * M_PER_DEG_LAT * math.cos(math.radians(mean_lat))
    dy = (elat - slat) * M_PER_DEG_LAT
    length_geometry_m = math.hypot(dx, dy)
    bearing_deg = math.degrees(math.atan2(dx, dy)) % 360.0
    return {
        "om": int(row["om"]),
        "state": row["st"],
        "start_lat": slat, "start_lon": slon,
        "end_lat": elat, "end_lon": elon,
        "spc_length_mi": float(row["len"]),
        "spc_length_m": float(row["len"]) * MILES_TO_M,
        "geometry_length_m": length_geometry_m,
        "track_bearing_deg": bearing_deg,
        "spc_width_yd": float(row["wid"]),
        "spc_width_m": float(row["wid"]) * YARDS_TO_M,
        "fatalities": int(row["fat"]),
        "note": "SPC length/width are damage-survey values; the great-circle "
                "geometry is recomputed here only as a consistency check",
    }


def _pair_search(xy: np.ndarray, speeds: np.ndarray, window_m: float,
                 cap: int = 8000) -> Dict[str, Any]:
    """Coherent inbound/outbound pair search among strong gates.

    Maximises |dv|/separation over gate pairs of opposite velocity sign with
    separation <= ``window_m``.  Gates are capped (by |v|) to keep the pair
    matrix bounded; the cap is recorded when it binds.
    """
    n = xy.shape[0]
    capped = False
    if n > cap:
        keep = np.argsort(-np.abs(speeds))[:cap]
        xy, speeds = xy[keep], speeds[keep]
        n, capped = cap, True
    sep = np.hypot(xy[None, :, 0] - xy[:, None, 0], xy[None, :, 1] - xy[:, None, 1])
    opposite = (np.sign(speeds)[:, None] * np.sign(speeds)[None, :]) < 0
    pairable = opposite & (sep <= window_m) & (sep > 0.0)
    shear = np.where(pairable, np.abs(speeds[:, None] - speeds[None, :]) / np.maximum(sep, 1.0), 0.0)
    i, j = np.unravel_index(int(np.argmax(shear)), shear.shape)
    if shear[i, j] <= 0.0:
        raise ValueError("no coherent opposite-sign couplet inside the search window")
    va, vb = float(speeds[i]), float(speeds[j])
    return {
        "inbound_speed_ms": min(va, vb),
        "outbound_speed_ms": max(va, vb),
        "gate_a": int(i), "gate_b": int(j),
        "separation_m": float(sep[i, j]),
        "azimuthal_shear_s1": float(shear[i, j]),
        "strong_gate_cap_applied": capped,
    }


def _gate_positions(radar: Dict[str, Any], sweep: int, max_range_m: float,
                    min_speed_ms: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Valid strong gates as (n,2) local-metric positions, speeds, indices."""
    vel = radar[f"sweep{sweep}_velocity"]
    invalid = radar[f"sweep{sweep}_velocity_mask"]
    rng = radar["range_m"]
    az = radar[f"sweep{sweep}_azimuth_deg"]
    valid = (~invalid) & np.isfinite(vel) & (rng[None, :] <= max_range_m)
    strong = valid & (np.abs(vel) >= min_speed_ms)
    idx = np.argwhere(strong)
    if idx.shape[0] == 0:
        raise ValueError(f"no valid gates with |v| >= {min_speed_ms} m/s inside {max_range_m} m")
    r = rng[idx[:, 1]]
    a = np.radians(az[idx[:, 0]])
    xy = np.stack([r * np.sin(a), r * np.cos(a)], axis=1)
    return xy, vel[idx[:, 0], idx[:, 1]].astype(float), idx


def observed_tornado_couplets(radar: Dict[str, Any], track: Dict[str, Any], sweep: int = 1,
                              max_range_m: float = 60000.0, search_radius_m: float = 3000.0,
                              window_m: float = 2500.0, min_speed_ms: float = 15.0) -> Dict[str, Any]:
    """Velocity couplet anchored to the SPC track geometry (ROADMAP milestone R2).

    Strong gates (|v| >= ``min_speed_ms``, matching the repository's own
    screening threshold) are restricted to ``search_radius_m`` of the SPC
    track segment, then the coherent opposite-sign pair with the largest
    |dv|/separation inside ``window_m`` is selected.  The result carries the
    gate-to-track distances, so the radar anchor and the survey track can be
    compared in metres.
    """
    radar_lat = float(radar["radar_latitude"][0])
    radar_lon = float(radar["radar_longitude"][0])
    m_per_deg_lon = M_PER_DEG_LAT * math.cos(math.radians(radar_lat))
    a_pt = np.array([(track["start_lon"] - radar_lon) * m_per_deg_lon,
                     (track["start_lat"] - radar_lat) * M_PER_DEG_LAT])
    b_pt = np.array([(track["end_lon"] - radar_lon) * m_per_deg_lon,
                     (track["end_lat"] - radar_lat) * M_PER_DEG_LAT])
    ab = b_pt - a_pt
    l2 = float(ab @ ab)

    xy, speeds, idx = _gate_positions(radar, sweep, max_range_m, min_speed_ms)
    t_param = np.clip(((xy - a_pt) @ ab) / l2, 0.0, 1.0)
    proj = a_pt[None, :] + t_param[:, None] * ab[None, :]
    dist = np.hypot(xy[:, 0] - proj[:, 0], xy[:, 1] - proj[:, 1])
    near = dist <= search_radius_m
    if not np.any(near):
        raise ValueError("no strong gates within the search radius of the SPC track")

    found = _pair_search(xy[near], speeds[near], window_m)
    local = np.flatnonzero(near)
    ga, gb = int(local[found["gate_a"]]), int(local[found["gate_b"]])
    rng = radar["range_m"]
    az = radar[f"sweep{sweep}_azimuth_deg"]
    nyq = radar[f"sweep{sweep}_nyquist_velocity_m_s"]
    mid = 0.5 * (xy[ga] + xy[gb])
    folded = bool(abs(speeds[ga]) >= float(nyq[idx[ga, 0]]) - 0.5 or
                  abs(speeds[gb]) >= float(nyq[idx[gb, 0]]) - 0.5)
    return {
        "sweep": sweep,
        "volume_start_utc": str(radar["volume_start_utc"]),
        "anchor_method": (f"strong gates (|v| >= {min_speed_ms} m/s) within {search_radius_m} m of the "
                          f"SPC track segment; coherent pair with separation <= {window_m} m"),
        "inbound_speed_ms": found["inbound_speed_ms"],
        "outbound_speed_ms": found["outbound_speed_ms"],
        "separation_m": found["separation_m"],
        "azimuthal_shear_s1": found["azimuthal_shear_s1"],
        "couplet_range_m": [float(rng[idx[ga, 1]]), float(rng[idx[gb, 1]])],
        "couplet_azimuth_deg": [float(az[idx[ga, 0]]), float(az[idx[gb, 0]])],
        "gate_to_track_distance_m": [float(dist[ga]), float(dist[gb])],
        "couplet_midpoint": {
            "latitude": radar_lat + mid[1] / M_PER_DEG_LAT,
            "longitude": radar_lon + mid[0] / m_per_deg_lon,
            "distance_to_track_midpoint_m": float(np.hypot(*(mid - 0.5 * (a_pt + b_pt)))),
        },
        "nyquist_folded": folded,
        "nyquist_limit_ms": float(np.min(nyq)),
        "min_speed_threshold_ms": min_speed_ms,
        "strong_gate_cap_applied": found["strong_gate_cap_applied"],
        "caveats": [
            "radial velocity is beam-projected and Nyquist-folded; no dealiasing was applied",
            "gate-to-gate separation at 0.48 deg is tens of metres - the shear value is a "
            "local gradient, not an azimuthal-shear product over a fixed kernel",
        ],
    }


def model_vortex_reference(npz_path: Path, z_below_m: float = 600.0) -> Dict[str, Any]:
    """Model-side near-surface vortex quantities from an ``export_fields`` NPZ.

    Computes, in the model's own SI frame: the near-surface vertical-vorticity
    centroid (argmax of zeta below ``z_below_m``), the peak azimuthal velocity
    about that centroid at the lowest model level, and a finite-difference
    azimuthal-shear proxy d(v_theta)/dr.  These are the same *kinds* of
    quantity as the radar couplet, which is exactly why the pair protocol
    below keeps ``comparable=false`` until the forward operator (beam
    geometry, folding, storm motion) is defined in a later milestone.
    """
    fields = np.load(npz_path, allow_pickle=False)
    x, y, z = fields["x"], fields["y"], fields["z"]
    u, v, w = fields["u"], fields["v"], fields["w"]
    dx, dy, dz = float(x[1] - x[0]), float(y[1] - y[0]), float(z[1] - z[0])

    wz = np.gradient(v, dx, axis=0, edge_order=2) - np.gradient(u, dy, axis=1, edge_order=2)
    kmax = max(int(np.searchsorted(z, z_below_m)), 1)
    near_surface = wz[:, :, :kmax]
    i_c, j_c, k_c = np.unravel_index(int(np.argmax(np.abs(near_surface))), near_surface.shape)
    x_c, y_c, z_c = float(x[i_c]), float(y[j_c]), float(z[k_c])

    k0 = 0
    uu, vv = u[:, :, k0], v[:, :, k0]
    ddx = x - x_c
    ddy = np.reshape(y - y_c, (-1, 1))
    r = np.sqrt(ddx * ddx + ddy * ddy)
    safe_r = np.where(r > 1e-6, r, 1.0)
    v_theta = (-ddy * uu + ddx * vv) / safe_r
    i_peak = int(np.argmax(np.abs(v_theta)))
    i2d = np.unravel_index(i_peak, v_theta.shape)
    r_peak = float(r[i2d])
    v_peak = float(v_theta[i2d])

    # Azimuthal-shear proxy: peak radial gradient of v_theta beyond the peak.
    r_flat, vt_flat = r.ravel(), v_theta.ravel()
    order = np.argsort(r_flat)
    r_sorted, vt_sorted = r_flat[order], vt_flat[order]
    # Multiple gates share a radius; bin before differentiating so the radial
    # gradient is well defined (monotone unique radii, mean v_theta per bin).
    r_unique, inverse = np.unique(r_sorted, return_inverse=True)
    counts = np.bincount(inverse)
    vt_binned = np.bincount(inverse, weights=vt_sorted) / np.maximum(counts, 1)
    in_range = r_unique > max(r_peak, dx)
    if np.count_nonzero(in_range) < 3:
        shear = 0.0
    else:
        dv_dr = np.gradient(vt_binned[in_range], r_unique[in_range])
        shear = float(np.max(np.abs(dv_dr)))

    return {
        "source_npz": str(npz_path),
        "near_surface_window_m": z_below_m,
        "centroid": {"x_m": x_c, "y_m": y_c, "z_m": z_c},
        "peak_vertical_vorticity_s1": float(np.max(np.abs(near_surface))),
        "peak_azimuthal_velocity_ms": v_peak,
        "peak_azimuthal_radius_m": r_peak,
        "azimuthal_shear_max_s1": shear,
        "grid_spacing_m": {"dx": dx, "dy": dy, "dz": dz},
        "frame": "model-fixed Eulerian frame; no storm tracking applied",
    }


def comparability_pairs(observed: Dict[str, Any], model: Dict[str, Any],
                        case_id: str = "stage6_unified_moore") -> List[Dict[str, Any]]:
    """Stage-6 pair protocol: explicit pairs, values, and comparable flags.

    Per plan item (G) and CONTRIBUTING.md rule 5, every pair stays
    ``comparable=false`` at this stage.  Each record carries the concrete
    reason, so a later milestone can flip a pair only by replacing its
    rationale with a documented forward operator.
    """
    pairs: List[Dict[str, Any]] = [
        {
            "pair_id": "P1_azimuthal_shear",
            "quantity": "peak gate-to-gate velocity shear of the track-anchored couplet",
            "units": "s^-1",
            "empirical_value": observed["azimuthal_shear_s1"],
            "model_value": model["azimuthal_shear_max_s1"],
            "comparable": False,
            "rationale": "radar side is a folded radial-velocity gate pair on beam geometry "
                         "(gate-to-gate separation tens of metres); model side is d(v_theta)/dr "
                         "about the vorticity centroid on the model grid (spacing hundreds of "
                         "metres). Same units, different sampling operators and smoothing "
                         "lengths - the beam-geometry forward operator is defined in a later "
                         "Stage-6 milestone.",
        },
        {
            "pair_id": "P2_peak_gate_speed",
            "quantity": "peak gate radial speed of the track-anchored couplet",
            "units": "m s^-1",
            "empirical_value": max(abs(observed["inbound_speed_ms"]), abs(observed["outbound_speed_ms"])),
            "model_value": None,
            "comparable": False,
            "rationale": "the model produces Cartesian velocity components; the "
                         "radar-observable radial projection (beam azimuth/elevation "
                         "sampling of sweeps 0-1) is not implemented in this stage, "
                         "so no model value is claimed rather than a wrong one.",
        },
        {
            "pair_id": "P3_translation_speed",
            "quantity": "vortex translation speed",
            "units": "m s^-1",
            "empirical_value": None,
            "model_value": None,
            "comparable": False,
            "rationale": "the SPC track gives an end-to-end survey speed and the "
                         "run is a fixed-frame experiment; a moving-frame "
                         "(storm-following) configuration is milestone R2 of "
                         "docs/ROADMAP.md and is intentionally not improvised here.",
        },
        {
            "pair_id": "P4_core_width",
            "quantity": "peak-azimuthal-velocity radius vs survey core width",
            "units": "m",
            "empirical_value": None,
            "model_value": model["peak_azimuthal_radius_m"],
            "comparable": False,
            "rationale": "the SPC width is a damage-survey width, not a velocity "
                         "core radius; converting between them requires a "
                         "documented damage-to-wind assumption that this "
                         "repository deliberately does not make.",
        },
        {
            "pair_id": "P5_anchor_position",
            "quantity": "geographic position of the radar couplet vs the SPC track",
            "units": "degrees / m",
            "empirical_value": {
                "latitude": observed["couplet_midpoint"]["latitude"],
                "longitude": observed["couplet_midpoint"]["longitude"],
                "gate_to_track_distance_m": observed["gate_to_track_distance_m"],
                "distance_to_track_midpoint_m": observed["couplet_midpoint"]["distance_to_track_midpoint_m"],
            },
            "model_value": None,
            "comparable": False,
            "rationale": "the radar anchor is expressed in geographic coordinates; the "
                         "model run is a fixed-frame experiment centred on the phi-seed, "
                         "so there is no model-side geographic position to compare until "
                         "the moving-frame mapping (ROADMAP R2) is implemented.",
        },
    ]
    return {
        "case_id": case_id,
        "protocol": "docs/ROADMAP.md milestone R3; flags flip only with a documented "
                    "forward operator and written rationale (CONTRIBUTING.md rule 5)",
        "pairs": pairs,
    }
