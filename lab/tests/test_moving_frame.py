"""Stage-6 R2 tests: storm-relative moving frame, track timing, radar-bounded seed.

Every expected value is recomputed from the committed CSV/NPZ records inside
the test, so the tests fail if either the records or the derivation change
without notice.
"""
import sys
from pathlib import Path

import numpy as np
import pytest

_LAB = Path(__file__).resolve().parents[1]
_REPO = _LAB.parent
for _path in (str(_LAB), str(_LAB / "unified")):
    if _path not in sys.path:
        sys.path.insert(0, _path)

from unified.moving_frame import (  # noqa: E402
    frame_transform,
    frame_velocity_vector,
    frame_position,
    load_committed_couplets,
    load_track_timing,
    radar_bound_velocity_scale,
    seed_protocol,
    storm_relative_wind_profile,
    time_alignment,
)
from unified.sounding import SOUNDING_CSV, UTC_12  # noqa: E402


def _radar_stub():
    return {"volume_start_utc": "2013-05-20T20:16:43Z",
            "volume_end_utc": "2013-05-20T20:20:50Z"}


@pytest.fixture(scope="module")
def timing():
    return load_track_timing()


@pytest.fixture(scope="module")
def couplet():
    return load_committed_couplets()["observed_reference"]["tornado_couplets_track_anchored"]


def test_track_timing_from_committed_records(timing):
    # SPC start 19:56:00Z, NCEI end 20:35:00Z -> exactly 39 minutes.
    assert timing["start_utc"] == "2013-05-20T19:56:00Z"
    assert timing["end_utc"] == "2013-05-20T20:35:00Z"
    assert timing["duration_s"] == 2340.0
    # SPC survey length 13.85 mi = 22289.4144 m over 2340 s.
    assert timing["spc_length_m"] == pytest.approx(13.85 * 1609.344)
    assert timing["survey_speed_spc_ms"] == pytest.approx(13.85 * 1609.344 / 2340.0)
    # Flat-metric geometry length and bearing from the committed endpoints.
    slat, slon = 35.284, -97.628
    elat, elon = 35.341, -97.3999
    mean_lat = 0.5 * (slat + elat)
    dx = (elon - slon) * 111320.0 * np.cos(np.radians(mean_lat))
    dy = (elat - slat) * 111320.0
    assert timing["geometry_length_m"] == pytest.approx(np.hypot(dx, dy))
    assert timing["track_bearing_deg"] == pytest.approx(np.degrees(np.arctan2(dx, dy)) % 360.0)


def test_time_alignment_is_computed_not_assumed(timing):
    alignment = time_alignment(timing, _radar_stub())
    assert alignment["tornado_to_volume_offset_s"] == 1243.0  # 20:16:43 - 19:56:00
    assert alignment["track_fraction_at_volume_start"] == pytest.approx(1243.0 / 2340.0)
    assert alignment["spc_label_local"] == "13:56:00"
    assert "CST" in alignment["spc_label_tz_note"]


def test_frame_velocity_components(timing):
    frame = frame_velocity_vector(timing)
    speed = timing["survey_speed_spc_ms"]
    rad = np.radians(timing["track_bearing_deg"])
    assert frame["east_ms"] == pytest.approx(speed * np.sin(rad))
    assert frame["north_ms"] == pytest.approx(speed * np.cos(rad))
    assert frame["speed_ms"] == pytest.approx(speed)
    # Moore 2013 moved roughly east-northeast: dominant eastward component.
    assert frame["east_ms"] > 2.0 * frame["north_ms"] > 0


def test_frame_position_along_track(timing):
    pos = frame_position(timing, 0.0)
    assert (pos["latitude"], pos["longitude"]) == pytest.approx((35.284, -97.628))
    pos = frame_position(timing, 2340.0)
    assert (pos["latitude"], pos["longitude"]) == pytest.approx((35.341, -97.3999))
    mid = frame_position(timing, 1170.0)
    assert mid["track_fraction"] == pytest.approx(0.5)


def test_radar_bound_velocity_scale(couplet):
    bound = radar_bound_velocity_scale(couplet, default_scale_ms=25.0)
    peak = max(abs(couplet["inbound_speed_ms"]), abs(couplet["outbound_speed_ms"]))
    assert bound["bounded_velocity_scale_ms"] == min(25.0, peak)
    assert bound["radar_folded_peak_ms"] == pytest.approx(peak)
    # A smaller default would be capped by the radar estimate, a larger one by the default.
    assert radar_bound_velocity_scale(couplet, default_scale_ms=10.0)["bounded_velocity_scale_ms"] == 10.0
    assert radar_bound_velocity_scale(couplet, default_scale_ms=99.0)["bounded_velocity_scale_ms"] == pytest.approx(peak)


def test_storm_relative_wind_profile(timing):
    frame = frame_velocity_vector(timing)
    z = np.array([0.0, 250.0, 3000.0])
    profile = storm_relative_wind_profile(SOUNDING_CSV, UTC_12, frame, z)
    from unified.moisture import load_wind_profile
    wind = load_wind_profile(SOUNDING_CSV, utc=UTC_12)
    expected_u = np.interp(z, wind["height_agl_m"], wind["u_ms"]) - frame["east_ms"]
    assert np.allclose(profile["u_storm_relative_ms"], expected_u)
    assert profile["observation_utc"] == UTC_12


def test_frame_transform_roundtrip_and_origin():
    bearing = 72.974
    east = np.array([1500.0, -800.0, 0.0])
    north = np.array([-300.0, 900.0, 0.0])
    x, y = frame_transform(east, north, 0.0, 0.0, bearing)
    # Inverse: east = x sin(b) + y cos(b); north = x cos(b) - y sin(b).
    rad = np.radians(bearing)
    east_back = x * np.sin(rad) + y * np.cos(rad)
    north_back = x * np.cos(rad) - y * np.sin(rad)
    assert np.allclose(east_back, east)
    assert np.allclose(north_back, north)
    # The origin maps to (0, 0) — the couplet midpoint is the frame origin.
    x0, y0 = frame_transform(np.array([0.0]), np.array([0.0]), 0.0, 0.0, bearing)
    assert (x0[0], y0[0]) == (0.0, 0.0)


def test_seed_protocol_documentation_complete(timing, couplet):
    alignment = time_alignment(timing, _radar_stub())
    frame = frame_velocity_vector(timing)
    bound = radar_bound_velocity_scale(couplet)
    z = np.linspace(0.0, 3000.0, 10)
    profile = storm_relative_wind_profile(SOUNDING_CSV, UTC_12, frame, z)
    from unified.moving_frame import build_seed_config
    from unified.run_unified_moore import moore_coriolis_f_s1
    config = build_seed_config(timing, alignment, frame, couplet, bound,
                               SOUNDING_CSV, UTC_12, moore_coriolis_f_s1(), grid=16)
    protocol = seed_protocol(timing, alignment, frame, couplet, bound, profile, config)
    for key in ("track_timing", "time_alignment", "frame_velocity", "velocity_bound",
                "seed_config", "observed_couplet", "acceptance", "limitations"):
        assert key in protocol
    assert protocol["seed_config"]["velocity_scale_ms"] == bound["bounded_velocity_scale_ms"]
    assert protocol["seed_config"]["moisture"] is True
    assert protocol["seed_config"]["ambient_wind"] is True
    assert protocol["seed_config"]["rotation"] is True
