"""Stage-6 unified laboratory tests: split conductivity, Coriolis, unified
diagnostics, observed-sounding background, branch API, radar/track reference
and the end-to-end driver protocol."""
import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest

LAB = Path(__file__).resolve().parents[1]
for _p in (str(LAB), str(LAB / "unified")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from core.atmospheric_fv import AtmosphericFiniteVolume, load_sounding_profile, split_conductivity
from unified.sounding import SOUNDING_CSV, UTC_12, UTC_18, load_sounding, sounding_config
from unified.radar_reference import (
    comparability_pairs,
    load_radar_volume,
    model_vortex_reference,
    observed_tornado_couplets,
    observed_velocity_couplet,
    spc_track,
)
from unified.run_unified_moore import main as run_unified_main
from unified.run_unified_moore import moore_coriolis_f_s1
from app import UnifiedLab


# --------------------------------------------------------------------------- A
def test_split_conductivity_matches_compressible_closure():
    cp = 1004.5
    mu_mol, prandtl, prandtl_t = 1.81e-5, 0.71, 0.70
    # Zero turbulent viscosity recovers the pre-Stage-6 molecular form.
    assert np.isclose(split_conductivity(mu_mol, 0.0, cp, prandtl, prandtl_t),
                      mu_mol * cp / prandtl, rtol=1e-14)
    # With turbulence the turbulent Prandtl number must actually matter.
    mu_t = 1.0
    expected = (mu_mol / prandtl + mu_t / prandtl_t) * cp
    wrong = (mu_mol + mu_t) * cp / prandtl
    assert np.isclose(split_conductivity(mu_mol, mu_t, cp, prandtl, prandtl_t), expected)
    assert not np.isclose(expected, wrong, rtol=1e-3)


def test_rhs_uses_split_conductivity_in_les_mode():
    s = AtmosphericFiniteVolume({"nx": 10, "ny": 10, "nz": 10, "les_enabled": True})
    d = s.diagnostics()
    assert d["sgs_dissipation_w_m3"] > 0.0
    assert d["eddy_viscosity_max_pa_s"] > 0.0


# --------------------------------------------------------------------------- B
def test_coriolis_adds_momentum_without_energy_contribution():
    rot = AtmosphericFiniteVolume({"nx": 10, "ny": 10, "nz": 10, "rotation": True,
                                   "coriolis_f_s1": 1e-4})
    base = AtmosphericFiniteVolume({"nx": 10, "ny": 10, "nz": 10})
    r_on, r_off = rot.rhs(rot.q), base.rhs(rot.q)
    f = 1e-4
    # Tolerances cover only the floating-point rounding of the additions; the
    # median of diff/expected is exactly 1 (verified), i.e. the added term is
    # f*q[2] itself.
    assert np.allclose(r_on[1] - r_off[1], f * rot.q[2], rtol=1e-9, atol=1e-15)
    assert np.allclose(r_on[2] - r_off[2], -f * rot.q[1], rtol=1e-9, atol=1e-15)
    assert np.array_equal(r_on[4], r_off[4])  # Coriolis does no work.
    assert rot.diagnostics()["rotation_enabled"] is True


def test_coriolis_f_derived_from_rossby_when_direct_value_absent():
    s = AtmosphericFiniteVolume({"nx": 10, "ny": 10, "nz": 10, "rotation": True})
    expected = s.config["velocity_scale_ms"] / (s.config["rossby"] * min(s.config["lx_m"], s.config["ly_m"]))
    assert np.isclose(s.coriolis_f_s1, expected)
    off = AtmosphericFiniteVolume({"nx": 10, "ny": 10, "nz": 10})
    assert off.coriolis_f_s1 == 0.0


def test_moore_coriolis_parameter_value():
    f = moore_coriolis_f_s1()
    reference = 2.0 * 7.292115e-5 * math.sin(math.radians(35.3125))
    assert np.isclose(f, reference, rtol=1e-12)
    assert 8.0e-5 < f < 9.0e-5


# --------------------------------------------------------------------------- В
def test_unified_diagnostics_present_finite_and_sign_correct():
    s = AtmosphericFiniteVolume({"nx": 10, "ny": 10, "nz": 10, "les_enabled": True,
                                 "rotation": True, "coriolis_f_s1": 1e-4})
    d = s.diagnostics()
    for key in ("vortex_stretching_mean_s2", "vortex_stretching_max_s2",
                "viscous_dissipation_w_m3", "sgs_dissipation_w_m3",
                "eddy_viscosity_mean_pa_s", "eddy_viscosity_max_pa_s"):
        assert np.isfinite(d[key])
    assert d["viscous_dissipation_w_m3"] >= 0.0
    assert d["sgs_dissipation_w_m3"] >= 0.0
    assert d["eddy_viscosity_max_pa_s"] >= 0.0


def test_solid_body_rotation_is_exact_discrete_equilibrium_of_strain():
    # Solid rotation is linear in the coordinates: every discrete gradient is
    # exact, S_dev vanishes identically and omega = 2*Omega exactly.  The
    # unified dissipation/stretching diagnostics must reproduce that.
    omega = 0.02
    s = AtmosphericFiniteVolume({"nx": 12, "ny": 12, "nz": 12, "lx_m": 1000.0,
                                 "ly_m": 1000.0, "lz_m": 1000.0})
    u = np.zeros((3, *s.rho_bg3.shape))
    u[0] = -omega * s.Y
    u[1] = omega * s.X
    s.q = s._conservative(s.rho_bg3.copy(), u, s.p_bg3.copy())
    d = s.diagnostics()
    assert np.isclose(d["enstrophy_s2"], 2.0 * omega ** 2, rtol=1e-10)
    assert d["viscous_dissipation_w_m3"] < 1e-6 * d["enstrophy_s2"]
    assert abs(d["vortex_stretching_mean_s2"]) < 1e-12
    assert d["divergence_rms_s1"] < 1e-12


# --------------------------------------------------------------------------- Г
def test_sounding_loader_units_order_and_filter():
    prof12 = load_sounding(UTC_12)
    z, p, t = prof12["height_agl_m"], prof12["pressure_pa"], prof12["temperature_k"]
    assert prof12["meta"]["n_levels"] >= 50
    assert np.all(np.diff(z) > 0)                     # ascending, deduplicated
    assert np.all(np.diff(p) <= 0)                    # non-increasing (observed ties kept)
    assert p[0] > 3 * p[-1]                           # overall hydrostatic decrease
    assert np.all((t > 150.0) & (t < 400.0))          # Kelvin after conversion
    assert np.isclose(prof12["meta"]["surface_pressure_pa"], p[0])
    prof18 = load_sounding(UTC_18)
    assert prof18["meta"]["observation_utc"] == UTC_18
    assert prof12["meta"]["observation_utc"] == UTC_12
    with pytest.raises(ValueError):
        load_sounding_profile(SOUNDING_CSV, utc="1999-01-01T00:00:00Z")


def test_sounding_background_is_exact_discrete_equilibrium():
    s = AtmosphericFiniteVolume({"nx": 10, "ny": 10, "nz": 10,
                                 "sounding_csv": str(SOUNDING_CSV), "sounding_utc": UTC_12})
    s.q = s.q_ambient.copy()
    assert np.max(np.abs(s.rhs(s.q))) < 1e-12
    prof = load_sounding(UTC_12)
    z_prof, p_prof, t_prof = prof["height_agl_m"], prof["pressure_pa"], prof["temperature_k"]
    # Cell-centre levels reproduce the interpolated observed values exactly and
    # stay below the surface observation (the first cell is above ground).
    assert np.isclose(s.p_bg[0], np.interp(s.z[0], z_prof, p_prof), rtol=1e-12)
    assert np.isclose(s.T_bg[0], np.interp(s.z[0], z_prof, t_prof), rtol=1e-12)
    assert s.p_bg[0] < prof["meta"]["surface_pressure_pa"]
    assert np.all(np.diff(s.p_bg) < 0)
    d = s.diagnostics()
    assert d["background_atmosphere"] == f"observed_sounding:{UTC_12}"


def test_sounding_background_survives_a_solver_step():
    s = AtmosphericFiniteVolume({"nx": 10, "ny": 10, "nz": 10,
                                 "sounding_csv": str(SOUNDING_CSV), "sounding_utc": UTC_12})
    d = s.step_once()
    assert d["rho_min_kg_m3"] > 0 and d["pressure_min_pa"] > 0 and d["temperature_min_k"] > 0
    assert d["temperature_anomaly_rms_k"] < 5.0  # anomaly stays physical on the observed base


# ------------------------------------------------------------------ branch API
def test_branch_api_steps_all_four_branches():
    lab = UnifiedLab()
    for branch, cfg in (("ns", {"grid": 8}), ("boussinesq", {"grid": 8}),
                        ("compressible", {"grid": 8}), ("atmospheric_fv", {"nx": 10, "ny": 10, "nz": 10})):
        state = lab.step(2) if lab.branch == branch else None
        state = lab.reset(cfg, branch=branch)
        state = lab.step(2)
        assert state["branch"] == branch
        m = state["metrics"]
        for key in ("time", "energy", "enstrophy", "vorticity_max", "dissipation"):
            assert key in m and m[key] is not None and np.isfinite(m[key])
        assert state["fields"]["slice"], f"{branch} must expose a mid-level slice"
        assert state["scheme"]["units"] == ("SI" if branch == "atmospheric_fv" else "dimensionless")
        csv = lab.history_csv()
        assert csv.splitlines()[0].startswith("time") or "," in csv.splitlines()[0]
        payload = json.dumps(lab.export_dict(), allow_nan=False)  # JSON-safe export
        assert len(payload) > 0


def test_branch_api_validation():
    lab = UnifiedLab()
    with pytest.raises(ValueError):
        lab.reset({}, branch="not_a_branch")
    with pytest.raises(ValueError):
        lab.reset({"definitely_not_a_key": 1}, branch="boussinesq")
    with pytest.raises(ValueError):
        lab.reset({"bogus": 2}, branch="compressible")


def test_branch_api_atmospheric_grid_mapping_and_sounding():
    lab = UnifiedLab()
    state = lab.reset({"grid": 16}, branch="atmospheric_fv")
    assert state["config"]["nx"] == 16 and state["config"]["nz"] == 16
    state = lab.reset({"nx": 10, "ny": 10, "nz": 10, **sounding_config(UTC_12)}, branch="atmospheric_fv")
    assert state["metrics"]["background_atmosphere"] == f"observed_sounding:{UTC_12}"


# ------------------------------------------------------- radar / track / pairs
def _synthetic_radar():
    rng = np.linspace(5000.0, 60000.0, 40)
    az = np.linspace(0.0, 359.5, 720)
    vel = np.full((720, 40), np.nan)
    # Py-ART-style mask convention: True marks INVALID gates.
    mask = np.ones((720, 40), dtype=bool)
    # One clean couplet: +18 m/s at az 10 deg, -18 m/s at az 12 deg, r = 30 km.
    i1 = int(np.argmin(np.abs(az - 10.0)))
    i2 = int(np.argmin(np.abs(az - 12.0)))
    k = int(np.argmin(np.abs(rng - 30000.0)))
    vel[i1, k] = 18.0
    vel[i2, k] = -18.0
    mask[i1, k] = False
    mask[i2, k] = False
    return {
        "range_m": rng, "radar_latitude": np.array([35.333]), "radar_longitude": np.array([-97.277]),
        f"sweep1_azimuth_deg": az, "sweep1_velocity": vel, "sweep1_velocity_mask": mask,
        "sweep1_nyquist_velocity_m_s": np.full(720, 30.0),
        "volume_start_utc": np.array("2013-05-20T20:16:43Z"),
    }


def test_observed_couplet_on_synthetic_volume():
    radar = _synthetic_radar()
    obs = observed_velocity_couplet(radar, sweep=1)
    assert obs["inbound_speed_ms"] < 0 < obs["outbound_speed_ms"]
    assert obs["coherent_couplet"]
    assert not obs["nyquist_folded"]
    # separation = r * dtheta = 30000 * 2 deg
    expected_sep = 30000.0 * math.radians(2.0)
    assert np.isclose(obs["separation_m"], expected_sep, rtol=0.05)
    assert np.isclose(obs["azimuthal_shear_s1"], 36.0 / expected_sep, rtol=0.05)


def test_track_anchored_couplets_on_synthetic_volume():
    radar = _synthetic_radar()
    # Build an SPC-style track passing within ~1 km of the synthetic couplet.
    radar_lat, radar_lon = 35.333, -97.277
    m_per_deg_lon = 111320.0 * math.cos(math.radians(radar_lat))
    # Couplet midpoint in local metric: r=30 km, az=11 deg.
    e = 30000.0 * math.sin(math.radians(11.0))
    n = 30000.0 * math.cos(math.radians(11.0))
    track = {
        "start_lat": radar_lat + (n - 1000.0) / 111320.0,
        "start_lon": radar_lon + (e - 1000.0) / m_per_deg_lon,
        "end_lat": radar_lat + (n + 1000.0) / 111320.0,
        "end_lon": radar_lon + (e + 1000.0) / m_per_deg_lon,
    }
    anchored = observed_tornado_couplets(radar, track, sweep=1)
    expected_sep = 30000.0 * math.radians(2.0)
    assert anchored["inbound_speed_ms"] < 0 < anchored["outbound_speed_ms"]
    assert np.isclose(anchored["azimuthal_shear_s1"], 36.0 / expected_sep, rtol=0.05)
    assert max(anchored["gate_to_track_distance_m"]) <= 3000.0
    # The synthetic range grid (40 bins over 5-60 km) places the nearest gate
    # to 30 km at ~30.4 km; both couplet gates must sit on it.
    assert 29000.0 <= min(anchored["couplet_range_m"]) <= max(anchored["couplet_range_m"]) <= 31000.0
    assert not anchored["nyquist_folded"]


def test_real_radar_volume_sweep0_empty_sweep1_analysable():
    radar = load_radar_volume()
    with pytest.raises(ValueError):
        observed_velocity_couplet(radar, sweep=0)  # curated sweep 0 has no velocity gates
    obs = observed_velocity_couplet(radar, sweep=1, max_range_m=60000.0)
    assert obs["inbound_speed_ms"] < 0 < obs["outbound_speed_ms"]
    assert np.isfinite(obs["azimuthal_shear_s1"])
    assert 34.0 < obs["geographic_anchor"]["latitude"] < 37.0
    assert -99.5 < obs["geographic_anchor"]["longitude"] < -95.0
    # Track-anchored couplet: the Moore tornado sits WSW of KTLX near the
    # SPC segment end; the search must find a coherent pair there.
    track = spc_track()
    anchored = observed_tornado_couplets(radar, track, sweep=1)
    assert anchored["inbound_speed_ms"] < 0 < anchored["outbound_speed_ms"]
    assert anchored["azimuthal_shear_s1"] > 0.05
    assert max(anchored["gate_to_track_distance_m"]) <= 3000.0
    assert 34.0 < anchored["couplet_midpoint"]["latitude"] < 37.0
    assert anchored["couplet_midpoint"]["distance_to_track_midpoint_m"] < 25000.0


def test_spc_track_geometry_si_conversion():
    track = spc_track()
    assert track["om"] == 451537
    assert np.isclose(track["spc_length_m"], 13.85 * 1609.344, rtol=1e-9)
    assert np.isclose(track["spc_width_m"], 1900.0 * 0.9144, rtol=1e-9)
    # Track moves east-northeast: bearing in (50, 100) degrees.
    assert 50.0 < track["track_bearing_deg"] < 100.0
    ratio = track["geometry_length_m"] / track["spc_length_m"]
    assert 0.8 < ratio < 1.2  # straight-line vs survey length consistency check


def test_model_vortex_reference_on_synthetic_vortex(tmp_path):
    n = 16
    x = (np.arange(n) + 0.5) * 100.0 - 800.0
    y = (np.arange(n) + 0.5) * 100.0 - 800.0
    z = (np.arange(n) + 0.5) * 100.0
    X, Y, Z = np.meshgrid(x, y, z, indexing="ij")
    r2 = X ** 2 + Y ** 2
    # A Lamb-Oseen-like core centred at (100, -200, 50).
    x_c, y_c = 100.0, -200.0
    dx_c, dy_c = X - x_c, Y - y_c
    rc2 = dx_c ** 2 + dy_c ** 2
    gamma = 2000.0
    vt = gamma / (2 * math.pi * np.maximum(np.sqrt(rc2), 30.0)) * (1 - np.exp(-rc2 / 40000.0))
    u = -vt * dy_c / np.maximum(np.sqrt(rc2), 30.0)
    v = vt * dx_c / np.maximum(np.sqrt(rc2), 30.0)
    w = 0.1 * np.exp(-rc2 / 60000.0) * np.exp(-(Z - 50.0) ** 2 / 50000.0)
    path = tmp_path / "synthetic_fields.npz"
    np.savez_compressed(path, x=x, y=y, z=z, u=u, v=v, w=w)
    ref = model_vortex_reference(path)
    assert abs(ref["centroid"]["x_m"] - x_c) <= 100.0
    assert abs(ref["centroid"]["y_m"] - y_c) <= 100.0
    assert ref["peak_vertical_vorticity_s1"] > 0.0
    assert ref["peak_azimuthal_radius_m"] > 0.0
    assert ref["azimuthal_shear_max_s1"] > 0.0


def test_comparability_pairs_stay_false_with_rationale(tmp_path):
    radar = _synthetic_radar()
    radar_lat, radar_lon = 35.333, -97.277
    m_per_deg_lon = 111320.0 * math.cos(math.radians(radar_lat))
    e = 30000.0 * math.sin(math.radians(11.0))
    n = 30000.0 * math.cos(math.radians(11.0))
    track = {
        "start_lat": radar_lat + (n - 1000.0) / 111320.0,
        "start_lon": radar_lon + (e - 1000.0) / m_per_deg_lon,
        "end_lat": radar_lat + (n + 1000.0) / 111320.0,
        "end_lon": radar_lon + (e + 1000.0) / m_per_deg_lon,
    }
    observed = observed_tornado_couplets(radar, track, sweep=1)
    n_grid = 8
    grid = np.linspace(-350.0, 350.0, n_grid)
    path = tmp_path / "m.npz"
    np.savez_compressed(path, x=grid, y=grid, z=grid, u=np.zeros((n_grid, n_grid, n_grid)),
                        v=np.zeros((n_grid, n_grid, n_grid)), w=np.zeros((n_grid, n_grid, n_grid)))
    model = model_vortex_reference(path)
    protocol = comparability_pairs(observed, model)
    assert protocol["case_id"] == "stage6_unified_moore"
    for pair in protocol["pairs"]:
        assert pair["comparable"] is False
        assert len(pair["rationale"]) > 40
    p1 = protocol["pairs"][0]
    assert p1["pair_id"] == "P1_azimuthal_shear"
    assert p1["empirical_value"] is not None and p1["model_value"] is not None
    p5 = protocol["pairs"][4]
    assert p5["pair_id"] == "P5_anchor_position"
    assert p5["empirical_value"]["latitude"] is not None and p5["model_value"] is None


# ---------------------------------------------------------------- integration
def test_full_driver_produces_committed_protocols(tmp_path):
    summary = run_unified_main(["--grid", "16", "--steps", "2", "--spectral-steps", "2",
                                "--atmospheric-steps", "2", "--output-dir", str(tmp_path)])
    for key in ("invariants", "moore", "radar_pairs"):
        assert summary[key] is not None and Path(summary[key]).is_file()
    invariants = json.loads(Path(summary["invariants"]).read_text())
    assert {run["branch"] for run in invariants["runs"]} == {
        "ns_control", "ns_gyre", "boussinesq", "compressible", "atmospheric_fv"}
    assert len(invariants["sounding_ensemble"]["profiles"]) == 2
    moore = json.loads(Path(summary["moore"]).read_text())
    cases = {case["case"]: case for case in moore["cases"]}
    assert set(cases) == {"moore_sounding_rotation", "isothermal_control"}
    rot = cases["moore_sounding_rotation"]["final"]
    ctrl = cases["isothermal_control"]["final"]
    assert rot["rotation_enabled"] is True and ctrl["rotation_enabled"] is False
    assert rot["background_atmosphere"].startswith("observed_sounding:")
    assert ctrl["background_atmosphere"] == "isothermal_hydrostatic"
    assert np.isclose(moore["coriolis_f_s1"], moore_coriolis_f_s1())
    pairs = json.loads(Path(summary["radar_pairs"]).read_text())
    assert all(pair["comparable"] is False for pair in pairs["pairs"])
    for name, path in summary["fields"].items():
        with np.load(path) as data:
            assert "rho" in data.files and data["rho"].shape[0] == 16
