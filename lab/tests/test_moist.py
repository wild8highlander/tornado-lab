"""Stage-6 repository-native moist branch tests.

Covers: dry-parent parity, the exact discrete equilibrium of the observed
moist background, the committed-column identities (mixing ratio, relative
humidity, virtual temperature), vapour-tracer conservation, the wind-profile
convention, the storm-relative frame and the moisture config guards.

No saturation-vapour-pressure, latent-heat or rain constants appear anywhere:
the repository contains none, and these tests pin that scope.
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

from core.atmospheric_fv import AtmosphericFiniteVolume  # noqa: E402
from unified.moisture import (  # noqa: E402
    MoistAtmosphericFiniteVolume,
    load_moisture_profile,
    load_wind_profile,
    saturation_mixing_ratio_from_rh,
    virtual_temperature_k,
    virtual_temperature_ratio,
)
from unified.moving_frame import frame_velocity_vector, load_track_timing  # noqa: E402

SOUNDING_CSV = _REPO / "empirical" / "data" / "curated" / "moore_soundings.csv"
UTC_12 = "2013-05-20T12:00:00Z"


def moist_small(**extra):
    config = {"nx": 10, "ny": 10, "nz": 10,
              "sounding_csv": str(SOUNDING_CSV), "sounding_utc": UTC_12,
              "moisture": True}
    config.update(extra)
    return MoistAtmosphericFiniteVolume(config)


def test_dry_default_matches_parent_bit_for_bit():
    a = AtmosphericFiniteVolume({"nx": 10, "ny": 10, "nz": 10})
    b = MoistAtmosphericFiniteVolume({"nx": 10, "ny": 10, "nz": 10})
    assert np.array_equal(a.q, b.q)
    assert np.array_equal(a.q_ambient, b.q_ambient)


def test_moist_background_is_exact_discrete_equilibrium():
    s = moist_small()
    s.q = s.q_ambient.copy()
    s.w_v = s.rho_bg3 * s.r_v_bg1[None, None, :]
    residual = s.rhs(s.q)
    assert np.max(np.abs(residual)) < 1e-12


def test_surface_mixing_ratio_is_the_committed_column():
    # The curated sounding's own mixing_ratio_g_kg column at the surface is
    # 15.11; the model carries it unchanged (no dewpoint formula involved).
    s = moist_small()
    observed = 15.11
    derived = float(np.mean(s.r_v_bg1[0]) * 1000.0)
    assert abs(derived - observed) < 0.2


def test_saturation_identity_uses_committed_rh():
    prof = load_moisture_profile(SOUNDING_CSV, utc=UTC_12)
    r_vs = saturation_mixing_ratio_from_rh(prof["mixing_ratio_kg_kg"],
                                           prof["relative_humidity_percent"])
    # RH = r_v / r_vs by definition; the identity must round-trip.
    rh_back = 100.0 * prof["mixing_ratio_kg_kg"] / r_vs
    assert np.allclose(rh_back, prof["relative_humidity_percent"], rtol=1e-12)


def test_virtual_temperature_identity_from_committed_columns():
    prof = load_moisture_profile(SOUNDING_CSV, utc=UTC_12)
    ratio = virtual_temperature_ratio(prof["theta_k"], prof["theta_v_k"])
    t_v = virtual_temperature_k(prof["temperature_k"], prof["theta_k"], prof["theta_v_k"])
    # theta_v / theta == T_v / T at a common pressure.
    assert np.allclose(t_v / prof["temperature_k"], ratio, rtol=1e-12)
    # The moist background is warmer than the dry one wherever theta_v > theta.
    assert np.all(t_v >= prof["temperature_k"] - 1e-9)


def test_tracer_transport_conserves_total_water_on_closed_domain():
    s = moist_small(periodic_horizontal=True)
    total0 = float(np.sum(s.w_v))
    for _ in range(3):
        s.step_once(1e-3)
    total1 = float(np.sum(s.w_v))
    assert abs(total1 - total0) <= 1e-12 * max(1.0, abs(total0))


def test_short_moist_run_stays_physical():
    s = moist_small()
    d = s.step_once()
    assert np.isfinite(d["speed_max_ms"]) and d["speed_max_ms"] > 0.0
    assert np.isfinite(d["vorticity_max_s1"]) and d["vorticity_max_s1"] > 0.0
    assert d["surface_mixing_ratio_g_kg"] > 0.0
    assert d["column_water_vapour_kg_m2"] > 0.0
    assert 0.0 < d["relative_humidity_surface_percent"] <= 120.0


def test_wind_profile_direction_convention():
    wind = load_wind_profile(SOUNDING_CSV, utc=UTC_12)
    speed = wind["meta"]["surface_wind_speed_ms"]
    direction = wind["meta"]["surface_wind_direction_deg"]
    u0, v0 = float(wind["u_ms"][0]), float(wind["v_ms"][0])
    assert abs(float(np.hypot(u0, v0)) - speed) < 1e-9
    # Direction is where the wind blows FROM: u = -speed sin(dir),
    # v = -speed cos(dir).  For the committed 160 deg surface wind both
    # components are non-zero and the east component is negative.
    assert abs(u0 + speed * np.sin(np.radians(direction))) < 1e-9
    assert abs(v0 + speed * np.cos(np.radians(direction))) < 1e-9
    assert u0 < 0.0


def test_ambient_wind_is_storm_relative():
    s = moist_small(ambient_wind=True, frame_velocity_east_ms=9.0,
                    frame_velocity_north_ms=3.0)
    rho, u, p, T = s.primitive(s.q_ambient)
    assert np.allclose(u[0, 0, 0, 0], float(s.u_amb1[0]))
    assert np.allclose(u[1, 0, 0, 0], float(s.v_amb1[0]))
    # The frame velocity is subtracted from the earth-relative observed wind.
    wind = load_wind_profile(SOUNDING_CSV, utc=UTC_12)
    u_obs = float(np.interp(s.z[0], wind["height_agl_m"], wind["u_ms"]))
    v_obs = float(np.interp(s.z[0], wind["height_agl_m"], wind["v_ms"]))
    assert abs(float(s.u_amb1[0]) - (u_obs - 9.0)) < 1e-12
    assert abs(float(s.v_amb1[0]) - (v_obs - 3.0)) < 1e-12


def test_moisture_requires_observed_sounding():
    with pytest.raises(ValueError):
        MoistAtmosphericFiniteVolume({"nx": 10, "ny": 10, "nz": 10, "moisture": True})


def test_moist_export_fields_carries_vapour(tmp_path):
    s = moist_small()
    path = s.export_fields(tmp_path / "fields.npz")
    with np.load(path, allow_pickle=False) as data:
        assert "mixing_ratio_vapour_kg_kg" in data.files
        assert "relative_humidity_percent" in data.files
        assert float(np.mean(data["mixing_ratio_vapour_kg_kg"][:, :, 0])) > 0.0
