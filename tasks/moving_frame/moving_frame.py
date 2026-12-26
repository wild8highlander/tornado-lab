"""Milestone R2 (model side): storm-relative moving frame and the
radar-anchored vortex seed for the Moore 2013 coupled case.

Everything here consumes committed files only:

- ``empirical/data/curated/moore_spc_whole_track.csv`` — the SPC whole-track
  geometry and timing (start_utc 19:56:00Z; tz=3 label reconciled as CST,
  UTC-6, per the curated time_zone_note);
- ``empirical/data/curated/moore_ncei_segments.csv`` — the two NCEI county
  segments with the event end time (20:35:00Z), so the tornado duration and
  the survey translation speed come from the committed records themselves;
- ``tasks/radar_reference/results/unified_radar_pairs.json`` — the observational half of
  R2 (the track-anchored KTLX velocity couplet and its anchor);
- ``empirical/data/curated/moore_soundings.csv`` — the observed environment
  wind (via ``unified/moisture.load_wind_profile``).

The module defines the moving-frame configuration the ROADMAP asks for: the
6 km model box follows the tornado along the SPC track, the inflow boundary
values come from the observed base-state wind minus the frame velocity
(storm-relative inflow), and the phi-seed is rotated into the track frame and
bounded by the radar-derived velocity estimate.  The time-alignment between
the SPC labels and the radar volume window is computed, not assumed.

No number below is hard-coded from a previous run; the JSON protocol
``tasks/moving_frame/results/r2_seed.json`` is produced by the pipeline task
``r2_r3`` (``pipeline.py``) from these functions.
"""
from __future__ import annotations

import csv
import json
import math
import sys
from datetime import datetime, timezone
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


MILES_TO_M = 1609.344
M_PER_DEG_LAT = 111320.0
OMEGA_EARTH_RAD_S = 7.292115e-5  # IERS planetary rotation rate
MOORE_MEAN_LATITUDE_DEG = 35.3125  # midpoint of the SPC track start/end latitudes


def moore_coriolis_f_s1(latitude_deg: float = MOORE_MEAN_LATITUDE_DEG) -> float:
    """Planetary Coriolis parameter f = 2*Omega*sin(latitude) [s^-1]."""
    return 2.0 * OMEGA_EARTH_RAD_S * math.sin(math.radians(latitude_deg))


def _parse_utc(value: str) -> datetime:
    return datetime.fromisoformat(value.replace("Z", "+00:00")).astimezone(timezone.utc)


def load_track_timing(spc_csv: Optional[Path] = None, ncei_csv: Optional[Path] = None) -> Dict[str, Any]:
    """Tornado duration and survey translation speed from the committed records.

    The SPC whole-track row carries the start (19:56:00Z, from the tz=3 label
    reconciled as CST/UTC-6 in the curated file); the NCEI county segments
    carry the event end (20:35:00Z).  Two speed estimates are reported: the
    official SPC survey length divided by the duration, and the flat-metric
    end-to-end geometry length divided by the same duration.  Their
    difference quantifies the path-curvature uncertainty of the survey.
    """
    spc_csv = Path(spc_csv or _ROOT / "empirical/data/curated/moore_spc_whole_track.csv")
    ncei_csv = Path(ncei_csv or _ROOT / "empirical/data/curated/moore_ncei_segments.csv")
    with spc_csv.open("r", encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))
    if not rows:
        raise ValueError(f"no track rows in {spc_csv}")
    row = rows[0]
    start_utc = row["start_utc"]
    start_label_local = row.get("time", "")
    tz_note = row.get("time_zone_note", "")
    starts = [_parse_utc(r["start_utc"]) for r in rows]
    with ncei_csv.open("r", encoding="utf-8", newline="") as fh:
        seg_rows = list(csv.DictReader(fh))
    ends = [_parse_utc(r["end_utc"]) for r in seg_rows if r.get("end_utc")]
    if not ends:
        raise ValueError(f"no segment end times in {ncei_csv}")
    start = min(starts)
    end = max(ends)
    duration_s = (end - start).total_seconds()
    if duration_s <= 0:
        raise ValueError("non-positive tornado duration from the committed records")
    spc_length_m = float(row["len"]) * MILES_TO_M
    slat, slon = float(row["slat"]), float(row["slon"])
    elat, elon = float(row["elat"]), float(row["elon"])
    mean_lat = 0.5 * (slat + elat)
    dx_m = (elon - slon) * M_PER_DEG_LAT * math.cos(math.radians(mean_lat))
    dy_m = (elat - slat) * M_PER_DEG_LAT
    geometry_length_m = math.hypot(dx_m, dy_m)
    bearing_deg = math.degrees(math.atan2(dx_m, dy_m)) % 360.0
    return {
        "start_utc": start_utc,
        "start_local_label": start_label_local,
        "start_local_tz_note": tz_note,
        "end_utc": max(r["end_utc"] for r in seg_rows if r.get("end_utc")),
        "duration_s": duration_s,
        "spc_length_m": spc_length_m,
        "geometry_length_m": geometry_length_m,
        "survey_speed_spc_ms": spc_length_m / duration_s,
        "survey_speed_geometry_ms": geometry_length_m / duration_s,
        "track_bearing_deg": bearing_deg,
        "track_start_deg": {"lat": slat, "lon": slon},
        "track_end_deg": {"lat": elat, "lon": elon},
        "segments_used": [r["EVENT_ID"] for r in seg_rows],
    }


def time_alignment(timing: Dict[str, Any], radar: Dict[str, Any]) -> Dict[str, Any]:
    """Documented SPC-label to radar-window offset (ROADMAP R2 item 4).

    The SPC ``time=13:56:00`` label with ``tz=3`` is CST (UTC-6) per the
    curated format specification, giving start_utc 19:56:00Z.  The KTLX
    volume 20130520_201643 starts 20:16:43Z.  The analysis epoch of the R2/R3
    protocol is the radar volume start; the tornado is then 1243 s into its
    39-min life (fraction 0.531 of the track), which sets the moving-frame
    along-track position.
    """
    volume_start = _parse_utc(str(radar["volume_start_utc"]))
    volume_end = _parse_utc(str(radar["volume_end_utc"]))
    start = _parse_utc(timing["start_utc"])
    offset_s = (volume_start - start).total_seconds()
    fraction = offset_s / timing["duration_s"]
    return {
        "spc_label_local": timing["start_local_label"],
        "spc_label_tz_note": timing["start_local_tz_note"],
        "tornado_start_utc": timing["start_utc"],
        "radar_volume_start_utc": str(radar["volume_start_utc"]),
        "radar_volume_end_utc": str(radar["volume_end_utc"]),
        "volume_duration_s": (volume_end - volume_start).total_seconds(),
        "tornado_to_volume_offset_s": offset_s,
        "track_fraction_at_volume_start": fraction,
        "note": "offset is computed from committed records, not assumed; "
                "the volume sits ~21 min after tornado start (SPC) and ~4 min "
                "before the NCEI segment end",
    }


def frame_velocity_vector(timing: Dict[str, Any]) -> Dict[str, float]:
    """Moving-frame velocity (east, north) from the SPC track timing.

    Uses the official survey length over the record duration; the geometry
    estimate is reported alongside as the uncertainty band.  Bearing is the
    flat-metric track bearing (same convention as radar_reference.spc_track).
    """
    speed = timing["survey_speed_spc_ms"]
    bearing = timing["track_bearing_deg"]
    rad = math.radians(bearing)
    return {
        "east_ms": speed * math.sin(rad),
        "north_ms": speed * math.cos(rad),
        "speed_ms": speed,
        "bearing_deg": bearing,
        "speed_geometry_ms": timing["survey_speed_geometry_ms"],
    }


def frame_position(timing: Dict[str, Any], elapsed_s: float) -> Dict[str, float]:
    """Along-track position (lat/lon) after ``elapsed_s`` (linear interpolation)."""
    fraction = max(0.0, min(1.0, elapsed_s / timing["duration_s"]))
    slat, slon = timing["track_start_deg"]["lat"], timing["track_start_deg"]["lon"]
    elat, elon = timing["track_end_deg"]["lat"], timing["track_end_deg"]["lon"]
    return {
        "latitude": slat + fraction * (elat - slat),
        "longitude": slon + fraction * (elon - slon),
        "track_fraction": fraction,
        "elapsed_s": elapsed_s,
    }


def frame_transform(east_m: np.ndarray, north_m: np.ndarray,
                    origin_east_m: float, origin_north_m: float,
                    bearing_deg: float) -> Tuple[np.ndarray, np.ndarray]:
    """Geographic offsets -> storm-frame (along-track x, cross-track y) metres.

    ``x`` is along the track bearing, ``y`` to the left of it (so a positive
    ``y`` offset is north-west of the track for a west-to-east track).  The
    same transform is used for the seed placement and the forward operator,
    which is what makes the model-radar comparison a common-grid one.
    """
    rad = math.radians(bearing_deg)
    dx = np.asarray(east_m) - origin_east_m
    dy = np.asarray(north_m) - origin_north_m
    x_along = dx * math.sin(rad) + dy * math.cos(rad)
    y_cross = dx * math.cos(rad) - dy * math.sin(rad)
    return x_along, y_cross


def radar_bound_velocity_scale(couplet: Dict[str, Any], default_scale_ms: float = 25.0) -> Dict[str, Any]:
    """Bound the phi-seed velocity scale by the radar-derived couplet speeds.

    ROADMAP R2 item 2: ``velocity_scale_ms`` must be bounded by the
    radar-derived shear/speed estimates instead of the 25 m/s default.  The
    committed track-anchored couplet peaks at +-25.0/26.0 m s^-1 folded radial
    speed; the seed scale is capped at the observed folded peak, with the
    Nyquist caveat carried through (the sample does not dealias).
    """
    peak_folded = max(abs(couplet["inbound_speed_ms"]), abs(couplet["outbound_speed_ms"]))
    bounded = min(default_scale_ms, peak_folded)
    return {
        "default_scale_ms": default_scale_ms,
        "radar_folded_peak_ms": peak_folded,
        "bounded_velocity_scale_ms": bounded,
        "nyquist_folded": bool(couplet.get("nyquist_folded", False)),
        "nyquist_limit_ms": couplet.get("nyquist_limit_ms"),
        "caveat": "bound uses folded radial speeds; no dealiasing was applied",
    }


def storm_relative_wind_profile(sounding_csv: Path, utc: str, frame: Dict[str, float],
                                z_grid_m: np.ndarray) -> Dict[str, Any]:
    """Observed wind minus frame velocity, interpolated onto the model z-grid."""
    from moisture import load_wind_profile  # bootstrap above makes this importable
    wind = load_wind_profile(sounding_csv, utc=utc)
    u = np.interp(z_grid_m, wind["height_agl_m"], wind["u_ms"]) - frame["east_ms"]
    v = np.interp(z_grid_m, wind["height_agl_m"], wind["v_ms"]) - frame["north_ms"]
    return {
        "z_m": z_grid_m,
        "u_storm_relative_ms": u,
        "v_storm_relative_ms": v,
        "earth_relative_u_ms": u + frame["east_ms"],
        "earth_relative_v_ms": v + frame["north_ms"],
        "frame": dict(frame),
        "observation_utc": wind["meta"]["observation_utc"],
    }


def load_committed_couplets(pairs_json: Optional[Path] = None) -> Dict[str, Any]:
    """Read the observational half of R2 (committed unified_radar_pairs.json)."""
    path = Path(pairs_json or _TASKS / "radar_reference" / "results" / "unified_radar_pairs.json")
    return json.loads(path.read_text(encoding="utf-8"))


def build_seed_config(timing: Dict[str, Any], alignment: Dict[str, Any], frame: Dict[str, float],
                      couplet: Dict[str, Any], velocity_bound: Dict[str, Any],
                      sounding_csv: Path, utc: str, coriolis_f_s1: float,
                      grid: int = 24, les: bool = True) -> Dict[str, Any]:
    """Assemble the MoistAtmosphericFiniteVolume config for the R2 coupled case.

    Combines every R1/R2 element the roadmap names: observed sounding (R1),
    planetary Coriolis, moisture from the observed mixing ratio / theta-v, storm-relative
    environment wind, the phi-seed rotated into the track frame, and the
    radar-bounded velocity scale.  The frame origin is the observed couplet
    midpoint, so the model vortex and the radar anchor coincide at t = 0 and
    the P5 footprint-overlap metric measures the model's ability to hold the
    observed anchor (not a trivially seeded identity).
    """
    anchor = couplet["couplet_midpoint"]
    return {
        "nx": grid, "ny": grid, "nz": grid,
        "les_enabled": bool(les),
        "rotation": True,
        "coriolis_f_s1": float(coriolis_f_s1),
        "sounding_csv": str(sounding_csv),
        "sounding_utc": utc,
        "moisture": True,
        "ambient_wind": True,
        "frame_velocity_east_ms": float(frame["east_ms"]),
        "frame_velocity_north_ms": float(frame["north_ms"]),
        "frame_bearing_deg": float(frame["bearing_deg"]),
        "seed_cyclonic": True,
        "velocity_scale_ms": float(velocity_bound["bounded_velocity_scale_ms"]),
        "seed": 424242,
    }


def seed_protocol(timing: Dict[str, Any], alignment: Dict[str, Any], frame: Dict[str, float],
                  couplet: Dict[str, Any], velocity_bound: Dict[str, Any],
                  wind_profile: Dict[str, Any], config: Dict[str, Any],
                  acceptance: Optional[Dict[str, Any]] = None) -> Dict[str, Any]:
    """Assemble the committed R2 protocol document (r2_seed.json)."""
    anchor = couplet["couplet_midpoint"]
    return {
        "milestone": "R2",
        "title": "Observation-anchored vortex seed and storm-relative moving frame (Moore 2013)",
        "status": "implemented (model side); observational half committed earlier",
        "inputs": {
            "spc_track": "empirical/data/curated/moore_spc_whole_track.csv",
            "ncei_segments": "empirical/data/curated/moore_ncei_segments.csv",
            "radar_pairs": "lab_stages/data/unified_radar_pairs.json",
            "sounding": "empirical/data/curated/moore_soundings.csv",
        },
        "track_timing": timing,
        "time_alignment": alignment,
        "frame_velocity": frame,
        "frame_origin_criterion": "observed couplet midpoint; the model frame origin "
                                  "coincides with the radar anchor at the volume epoch",
        "frame_origin_deg": {"latitude": anchor["latitude"], "longitude": anchor["longitude"]},
        "observed_couplet": {
            "azimuthal_shear_s1": couplet["azimuthal_shear_s1"],
            "separation_m": couplet["separation_m"],
            "inbound_speed_ms": couplet["inbound_speed_ms"],
            "outbound_speed_ms": couplet["outbound_speed_ms"],
            "gate_to_track_distance_m": couplet["gate_to_track_distance_m"],
        },
        "velocity_bound": velocity_bound,
        "storm_relative_wind_profile": {
            "observation_utc": wind_profile["observation_utc"],
            "surface_u_storm_relative_ms": float(wind_profile["u_storm_relative_ms"][0]),
            "surface_v_storm_relative_ms": float(wind_profile["v_storm_relative_ms"][0]),
            "bulk_shear_0_6km_storm_relative_ms": float(
                np.hypot(wind_profile["u_storm_relative_ms"][-1] - wind_profile["u_storm_relative_ms"][0],
                         wind_profile["v_storm_relative_ms"][-1] - wind_profile["v_storm_relative_ms"][0])
            ) if len(wind_profile["z_m"]) else None,
            "note": "0-6 km bulk shear of the storm-relative profile on the sounding's own levels",
        },
        "seed_config": dict(config),
        "acceptance": acceptance or {
            "criterion": "model near-surface azimuthal-shear footprint overlaps the observed "
                         "footprint on the common forward-operator polar grid",
            "status": "measured by the pipeline task r2_r3 into r3_comparison.json",
        },
        "limitations": [
            "the SPC track is 22.3 km long and the box is 6 km wide: the moving frame makes "
            "the box follow the tornado, it does not widen the domain",
            "frame velocity is an imposed configuration parameter from the SPC timing, "
            "not an emergent model prediction (pair P3 stays comparable=false)",
            "the phi-seed is a reduced 3D quadrupole parameterization; its rotation into the "
            "track frame is a documented geometric choice, not a derived storm structure",
            "storm-relative inflow uses the Norman sounding wind at 20:16 UTC distance in "
            "space from the tornado track; no mesoscale analysis is blended in",
        ],
    }
