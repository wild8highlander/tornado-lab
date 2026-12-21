"""Stage-6 max-physics lane: moist thermodynamics extension tests.

Covers: dry-parent parity, the exact discrete equilibrium of the moist
observed background, water conservation of the saturation adjustment and of
the tracer transport, the latent-heating rate law, the virtual-density
factor, the wind-profile convention, and the moisture/wind config guards.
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

from atmospheric_fv import AtmosphericFiniteVolume  # noqa: E402
from moisture import (  # noqa: E402
    EPSILON,
    MoistAtmosphericFiniteVolume,
    latent_heat_vaporization_j_kg,
    load_wind_profile,
    moist_density_factor,
    saturation_vapour_pressure_pa,
)
from moving_frame import frame_velocity_vector, load_track_timing  # noqa: E402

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
    s.w_c = np.zeros_like(s.w_v)
    residual = s.rhs(s.q)
    assert np.max(np.abs(residual)) < 1e-12


def test_surface_mixing_ratio_matches_observed_column():
    # The curated sounding's own mixing_ratio_g_kg column at the surface is
    # 15.11; the dewpoint-derived profile must agree within rounding.
    s = moist_small()
    observed = 15.11
    derived = float(np.mean(s.r_v_bg1[0]) * 1000.0)
    assert abs(derived - observed) < 0.2


def test_saturation_adjustment_conserves_total_water():
    s = moist_small(velocity_scale_ms=25.0)
    s._current_dt = 0.01
    s._compute_adjustment_sources(0.01)
    src = s._src_v + s._src_c  # d(rho r_v)/dt + d(rho r_c)/dt
    assert float(np.sum(src)) == 0.0
    # Condensation only moves water between tracers, cell by cell.
    assert np.allclose(s._src_v, -s._src_c)


def test_condensation_releases_latent_heat_at_correct_rate():
    s = moist_small()
    rho, u, p, T = s.primitive(s.q_ambient)
    e_s = saturation_vapour_pressure_pa(float(T[5, 5, 5]))
    r_vs = EPSILON * e_s / (float(p[5, 5, 5]) - e_s)
    s.w_v = rho * r_vs * 1.01  # 1% supersaturation everywhere
    dt = 0.1
    s._current_dt = dt
    s._compute_adjustment_sources(dt)
    dv = s._src_v[5, 5, 5] * dt / float(rho[5, 5, 5])  # condensed mixing ratio
    latent_rate = float(s._latent_rate[5, 5, 5])
    expected = float(rho[5, 5, 5]) * float(latent_heat_vaporization_j_kg(float(T[5, 5, 5]))) * (-dv) / dt
    assert dv < 0  # vapour loses mass
    assert abs(latent_rate - expected) / expected < 1e-12


def test_evaporation_cools():
    s = moist_small()
    rho, u, p, T = s.primitive(s.q_ambient)
    # Uniform 1% subsaturation everywhere: every cell evaporates condensate.
    e_s = saturation_vapour_pressure_pa(T)
    r_vs = EPSILON * e_s / np.maximum(p - e_s, 1e-6)
    s.w_v = rho * r_vs * 0.99
    s.w_c = rho * 0.01 * np.ones_like(rho)
    s._current_dt = 0.1
    s._compute_adjustment_sources(0.1)
    assert float(np.max(s._latent_rate)) < 0.0  # cooling everywhere
    assert float(np.max(s._src_c)) < 0.0        # condensate evaporates


def test_tracer_transport_conserves_total_water_on_closed_domain():
    s = MoistAtmosphericFiniteVolume({
        "nx": 10, "ny": 10, "nz": 10,
        "sounding_csv": str(SOUNDING_CSV), "sounding_utc": UTC_12,
        "moisture": True,
        "periodic_horizontal": True, "characteristic_boundaries": False,
        "lx_m": 6000.0, "ly_m": 6000.0, "lz_m": 3000.0,
    })
    # Divergence-free solid rotation, no condensation (profile subsaturated).
    omega = 1e-3
    u = np.zeros((3, *s.rho_bg3.shape))
    u[0] = -omega * s.Y
    u[1] = omega * s.X
    s.q = s._conservative(s.rho_bg3.copy(), u, s.p_bg3.copy())
    total0 = float(np.sum(s.w_v + s.w_c))
    for _ in range(3):
        s.step_once()
    total1 = float(np.sum(s.w_v + s.w_c))
    assert abs(total1 - total0) / total0 < 1e-12


def test_short_moist_run_stays_physical():
    s = moist_small(velocity_scale_ms=25.0)
    for _ in range(2):
        d = s.step_once()
    assert d["rho_min_kg_m3"] > 0
    assert d["pressure_min_pa"] > 0
    assert d["temperature_min_k"] > 0
    assert d["mixing_ratio_min_g_kg"] >= 0.0
    assert d["condensate_max_g_kg"] >= 0.0
    assert d["surface_mixing_ratio_g_kg"] > 0.0
    assert 0.0 < d["column_water_vapour_mm"] < 100.0  # observed range is ~20 mm


def test_virtual_density_factor_limits():
    assert moist_density_factor(np.zeros(1), np.zeros(1))[0] == 1.0
    beta_vap = moist_density_factor(np.array([0.015]), np.zeros(1))[0]
    assert 0.9 < beta_vap < 1.0  # unsaturated vapour is buoyant
    beta_load = moist_density_factor(np.array([0.015]), np.array([0.02]))[0]
    assert beta_load > 1.0  # condensate loading outweighs vapour buoyancy
    # Analytic identity: beta = (1 + r_v + r_c) / (1 + r_v / eps)
    rv, rc = 0.012, 0.003
    assert moist_density_factor(np.array([rv]), np.array([rc]))[0] == pytest.approx((1 + rv + rc) / (1 + rv / EPSILON))


def test_wind_profile_direction_convention():
    wind = load_wind_profile(SOUNDING_CSV, utc=UTC_12)
    # First observed row: direction 160 deg (from SSE), speed 3.6 m/s.
    assert abs(wind["u_ms"][0] - (-3.6 * np.sin(np.radians(160.0)))) < 1e-12
    assert abs(wind["v_ms"][0] - (-3.6 * np.cos(np.radians(160.0)))) < 1e-12


def test_ambient_wind_is_storm_relative():
    timing = load_track_timing()
    frame = frame_velocity_vector(timing)
    s = moist_small(ambient_wind=True,
                    frame_velocity_east_ms=frame["east_ms"],
                    frame_velocity_north_ms=frame["north_ms"])
    wind = load_wind_profile(SOUNDING_CSV, utc=UTC_12)
    # The lowest model level is the first CELL CENTER (z = dz/2), so the
    # expected value is the interpolated profile there, not the surface row.
    u0 = np.interp(s.z[0], wind["height_agl_m"], wind["u_ms"]) - frame["east_ms"]
    v0 = np.interp(s.z[0], wind["height_agl_m"], wind["v_ms"]) - frame["north_ms"]
    assert np.allclose(s.u_amb1[0], u0)
    assert np.allclose(s.v_amb1[0], v0)
    # q_ambient carries the storm-relative environment wind.
    rho, u, p, T = s.primitive(s.q_ambient)
    assert np.allclose(np.mean(u[0][:, :, 0]), u0, atol=1e-12)


def test_moisture_requires_observed_sounding():
    with pytest.raises(ValueError):
        MoistAtmosphericFiniteVolume({"nx": 10, "ny": 10, "nz": 10, "moisture": True})
    with pytest.raises(ValueError):
        MoistAtmosphericFiniteVolume({"nx": 10, "ny": 10, "nz": 10, "ambient_wind": True})


def test_moist_export_fields_carries_water_budgets(tmp_path):
    s = moist_small(velocity_scale_ms=25.0)
    s.step_once()
    path = s.export_fields(tmp_path / "fields.npz")
    with np.load(path, allow_pickle=False) as data:
        assert "mixing_ratio_vapour_kg_kg" in data.files
        assert "mixing_ratio_condensate_kg_kg" in data.files
        assert "virtual_density_factor" in data.files
