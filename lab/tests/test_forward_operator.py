"""Stage-6 R3 tests: the radar forward operator and the comparability protocol.

Covers the standard beam-height model, the radial projection sign convention,
Nyquist folding, the common-grid azimuthal shear stencil, trilinear sampling
(including outside-domain masking), the forward operator on a synthetic
storm-frame vortex, the pair flags, and the observed common-grid peak against
the committed indicator table.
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

from unified.forward_operator import (  # noqa: E402
    beam_height_m,
    comparability_pairs_v2,
    forward_operate_fields,
    nyquist_fold,
    observed_common_grid,
    polar_azimuthal_shear,
    radial_velocity,
    sample_trilinear,
    sweep_gate_geometry,
)
from unified.radar_reference import load_radar_volume, spc_track  # noqa: E402
from unified.sounding import SOUNDING_CSV  # noqa: E402


@pytest.fixture(scope="module")
def radar():
    return load_radar_volume()


def test_beam_height_formula_limits():
    # Zero range -> beam at the radar; large range at 0.48 deg stays in the
    # 400-700 m band over 50 km (tilt + 4/3-earth curvature).
    h0 = beam_height_m(np.array([0.0]), np.array([0.48]))
    assert h0[0, 0] == pytest.approx(0.0, abs=1e-9)
    h50 = float(beam_height_m(np.array([50000.0]), np.array([0.48]))[0, 0])
    assert 400.0 < h50 < 700.0
    ke_re = (4.0 / 3.0) * 6371000.0
    expected = np.sqrt(50000.0 ** 2 + ke_re ** 2 + 2 * 50000.0 * ke_re * np.sin(np.radians(0.48))) - ke_re
    assert h50 == pytest.approx(float(expected))
    # Monotone in range (single elevation: the function broadcasts az x range).
    r = np.linspace(1000.0, 60000.0, 25)
    heights = beam_height_m(r, np.full((1,), 0.5))[0, :]
    assert np.all(np.diff(heights) > 0)


def test_radial_projection_sign_convention():
    az = np.array([90.0, 270.0])       # due east, due west rays
    el = np.array([0.0, 0.0])
    u = np.full((2, 1), 10.0)          # uniform 10 m/s east wind
    v = np.zeros((2, 1))
    w = np.zeros((2, 1))
    v_r = radial_velocity(u, v, w, az, el)
    assert v_r[0, 0] == pytest.approx(10.0)    # blowing away from the radar
    assert v_r[1, 0] == pytest.approx(-10.0)   # toward the radar


def test_nyquist_fold_wraps_into_band():
    nyq = np.array([26.0])
    assert nyquist_fold(np.array([[30.0]]), nyq)[0, 0] == pytest.approx(-22.0)
    assert nyquist_fold(np.array([[-30.0]]), nyq)[0, 0] == pytest.approx(22.0)
    assert nyquist_fold(np.array([[26.0]]), nyq)[0, 0] == pytest.approx(-26.0)
    folded = nyquist_fold(np.linspace(-60, 60, 121)[None, :], np.full((1, 121), 26.0))
    assert np.max(np.abs(folded)) <= 26.0 + 1e-12


def test_polar_azimuthal_shear_value_and_wraparound():
    n_rays, n_gates = 720, 50
    az = np.arange(n_rays) * 0.5
    rng = np.linspace(1000.0, 5000.0, n_gates)
    # Linear azimuthal ramp: v = 0.02 * az (deg) -> dv/daz = 0.02 m/s per deg.
    v = np.tile(0.02 * az[:, None], (1, n_gates))
    shear = polar_azimuthal_shear(v, az, rng)
    # Central difference spans 1 deg (two 0.5 deg neighbour steps):
    # dv = 0.02 over the arc range * radians(1 deg).
    arc = rng * np.radians(1.0)
    assert np.allclose(np.nanmean(shear[5:-5], axis=0), 0.02 / arc, rtol=1e-9)
    # Wraparound: rays 0 and 719 must use their cyclic neighbours, no NaN edge.
    assert np.isfinite(shear[0]).all() and np.isfinite(shear[-1]).all()
    # NaN propagates.
    v[3, 7] = np.nan
    assert np.isnan(polar_azimuthal_shear(v, az, rng)[2:5, 7]).any()


def test_sample_trilinear_exact_and_nan_outside():
    x = np.linspace(-3000.0, 3000.0, 9)
    y = np.linspace(-3000.0, 3000.0, 9)
    z = np.linspace(0.0, 3000.0, 9)
    X, Y, Z = np.meshgrid(x, y, z, indexing="ij")
    field = 2.0 * X + 3.0 * Y - 1.0 * Z + 5.0   # trilinear-exact linear field
    px = np.array([100.0, -3000.0, 3500.0])
    py = np.array([-200.0, 0.0, 0.0])
    pz = np.array([500.0, 1500.0, 1500.0])
    out = sample_trilinear(field, x, y, z, px, py, pz)
    assert out[0] == pytest.approx(2 * 100 + 3 * -200 - 500 + 5)
    # Clamped on the boundary: x=-3000, y=0, z=1500 -> 2(-3000) + 3(0) - 1500 + 5.
    assert out[1] == pytest.approx(2 * -3000 + 3 * 0 - 1 * 1500 + 5.0)
    assert np.isnan(out[2])                          # outside -> NaN, like invalid gates


def test_sweep_gate_geometry_heights(radar):
    geom = sweep_gate_geometry(radar, 1, SOUNDING_CSV)
    assert geom["east_m"].shape == (720, 380)
    # First sweep-1 gate height: 4/3-earth beam height at ~0.5 deg over the
    # first range gate, plus radar altitude (388 m) minus station (345 m).
    assert geom["height_agl_m"][0, 0] > 0
    assert geom["height_agl_m"][:, 0].max() < 1000.0   # low sweep stays near the ground
    assert geom["elevation_deg"].mean() == pytest.approx(0.5187, abs=1e-2)


def test_forward_operate_synthetic_along_track_flow(radar):
    """Uniform along-track wind in the storm frame -> expected radial projection."""
    track = spc_track()
    bearing = track["track_bearing_deg"]
    origin = {"latitude": 35.3214, "longitude": -97.4130}
    fields = {
        "x": np.linspace(-3000.0, 3000.0, 9),
        "y": np.linspace(-3000.0, 3000.0, 9),
        "z": np.linspace(0.0, 3000.0, 9),
        "u": np.full((9, 9, 9), 10.0),   # 10 m/s along-track
        "v": np.zeros((9, 9, 9)),
        "w": np.zeros((9, 9, 9)),
    }
    out = forward_operate_fields(fields, radar, sweep=1, track=track, origin_deg=origin,
                                 bearing_deg=bearing, sounding_csv=SOUNDING_CSV,
                                 max_range_m=4500.0)
    assert out["valid_gates"] > 0
    # Gates inside the box see the same uniform wind; the projection magnitude
    # must reach the along-track speed projected onto the beam for some ray.
    rad = np.radians(bearing)
    expected_max = 10.0 * np.abs(np.sin(rad) * np.cos(np.radians(0.5)))
    assert out["peak_folded_gate_speed_ms"] >= 0.9 * expected_max
    # Most 60 km gates are outside the 6 km box: masked, not faked.
    v_r = out["fields"]["v_r_folded"]
    assert np.isnan(v_r).any()


def test_observed_common_grid_peak_matches_committed_indicator(radar):
    observed = observed_common_grid(radar, sweep=1)
    # radar_indicators.csv: sweep1 velocity min/max = -26 / +26 m/s.
    assert observed["peak_gate_speed_ms"] == pytest.approx(26.0)
    assert observed["peak_common_grid_shear_s1"] > 0


def _synthetic_model_forward():
    return {
        "couplet": {"azimuthal_shear_s1": 0.44, "inbound_speed_ms": -21.0,
                    "outbound_speed_ms": 24.0, "gates_used": 120},
        "peak_folded_gate_speed_ms": 24.7,
        "peak_common_grid_shear_s1": 0.21,
        "shear_footprint_centroid_frame_m": {"x_along": 120.0, "y_cross": -80.0},
    }


def test_comparability_flags_earned_per_pair():
    observed_committed = {"azimuthal_shear_s1": 0.4331, "inbound_speed_ms": -21.5,
                          "outbound_speed_ms": 25.0}
    observed_grid = {"peak_gate_speed_ms": 26.0, "peak_common_grid_shear_s1": 0.23}
    protocol = comparability_pairs_v2(observed_committed, observed_grid,
                                      _synthetic_model_forward(), model_dx_m=375.0)
    flags = {p["pair_id"]: p["comparable"] for p in protocol["pairs"]}
    assert flags["P1_azimuthal_shear"] is True
    assert flags["P2_peak_gate_speed"] is True
    assert flags["P5_anchor_position"] is True
    assert flags["P3_translation_speed"] is False
    assert flags["P4_core_width"] is False
    for pair in protocol["pairs"]:
        if pair["comparable"]:
            # CI assertion requirement: comparable=true must reference the protocol.
            assert pair["protocol_reference"].endswith("stage6_r3_comparison.json")
            assert pair["forward_operator"]
    # P5 tolerance: max(1000, 4*dx) with dx=375 -> 1500 m; offset 144 m is inside.
    assert protocol["centroid_tolerance_m"] == pytest.approx(1500.0)
    p5 = next(p for p in protocol["pairs"] if p["pair_id"] == "P5_anchor_position")
    assert p5["within_tolerance"] is True
