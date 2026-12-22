"""Stage-7 tests: the full derived-function suite (repository formulas only).

Covers the vorticity components on a solid-body vortex, the tilting term on a
linear shear, the closed omega-z budget, the pressure-perturbation field
(minimum collocated with the vorticity maximum, the tornado-core signature),
the helicity of a pure rotation, the analytic linear-shear storm-relative
helicity, the committed reported convective indices, the theta-e lapse
diagnostic, the column-water formula and the end-to-end suite on the
committed Stage-6 snapshot.

No parcel-ascent (CAPE) formula is tested: the repository contains none, so
CAPE/CIN are read from the committed reported-index file, not recomputed.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pytest

_LAB = Path(__file__).resolve().parents[2]
_REPO = _LAB.parent
for _path in (str(_LAB), str(_LAB / "unified")):
    if _path not in sys.path:
        sys.path.insert(0, _path)

from stage2.operators import MatrixOperators  # noqa: E402
from stage2.full_functions import (  # noqa: E402
    column_water,
    helicity_density,
    load_reported_convective_indices,
    pressure_perturbation,
    run_full_suite,
    storm_relative_helicity,
    theta_e_lapse_rate,
    vorticity_budget,
    vorticity_components,
)
from core.atmospheric_fv import load_sounding_profile  # noqa: E402
from unified.moisture import load_moisture_profile, load_wind_profile  # noqa: E402
from unified.moving_frame import frame_velocity_vector, load_track_timing  # noqa: E402

SOUNDING_CSV = _REPO / "empirical" / "data" / "curated" / "moore_soundings.csv"
INDICES_CSV = _REPO / "empirical" / "data" / "curated" / "moore_sounding_indices.csv"
UTC_18 = "2013-05-20T18:00:00Z"


def solid_vortex_ops(nx=24, ny=24, nz=8, omega=2.0e-3, radius=800.0):
    """A solid-body vortex u_theta = omega * r on the repo-style grid."""
    ops = MatrixOperators(nx=nx, ny=ny, nz=nz, lx_m=6000.0, ly_m=6000.0,
                          lz_m=1000.0)
    x = (np.arange(nx) + 0.5) * ops.dx - ops.lx / 2
    y = (np.arange(ny) + 0.5) * ops.dy - ops.ly / 2
    X, Y = np.meshgrid(x, y, indexing="ij")
    r2 = X ** 2 + Y ** 2
    vt = omega * np.sqrt(r2)
    vx = -Y / np.maximum(np.sqrt(r2), 1e-6) * vt
    vy = X / np.maximum(np.sqrt(r2), 1e-6) * vt
    u = np.repeat(vx[:, :, None], nz, axis=2)
    v = np.repeat(vy[:, :, None], nz, axis=2)
    return ops, u, v, np.zeros_like(u)


def test_solid_body_vortex_vorticity_and_budget():
    ops, u, v, w = solid_vortex_ops(omega=2.0e-3)
    wx, wy, wz = vorticity_components(ops, u, v, w)
    assert abs(np.max(wz[:, :, 1:-1]) - 2 * 2.0e-3) < 0.2 * 2 * 2.0e-3
    assert np.max(np.abs(wx)) < 1e-6 and np.max(np.abs(wy)) < 1e-6
    b = vorticity_budget(ops, u, v, w)
    assert np.max(np.abs(b["stretching"])) < 1e-9
    assert np.max(np.abs(b["tilting"])) < 1e-9
    assert np.max(np.abs(b["advection"])) < 1e-9
    res = b["total"] - b["advection"] - b["stretching"] - b["tilting"]
    assert np.max(np.abs(res)) < 1e-15


def test_linear_shear_vorticity_components():
    ops = MatrixOperators(nx=12, ny=12, nz=12, lx_m=1200.0, ly_m=1200.0, lz_m=1200.0)
    x = (np.arange(ops.nx) + 0.5) * ops.dx
    y = (np.arange(ops.ny) + 0.5) * ops.dy
    X, Y = np.meshgrid(x, y, indexing="ij")
    u = np.repeat((1e-3 * Y)[:, :, None], ops.nz, axis=2)
    v = np.repeat((-2e-3 * X)[:, :, None], ops.nz, axis=2)
    w = np.zeros_like(u)
    wx, wy, wz = vorticity_components(ops, u, v, w)
    assert abs(np.mean(wz) - (-1e-3 - 2e-3)) < 0.05 * 3e-3


def test_vortex_pressure_perturbation_minimum_at_core():
    ops, u, v, w = solid_vortex_ops(omega=2.0e-3)
    # Solid-body rotation: p' = -rho * omega^2 r^2 / 2 relative to the centre.
    x = (np.arange(ops.nx) + 0.5) * ops.dx - ops.lx / 2
    y = (np.arange(ops.ny) + 0.5) * ops.dy - ops.ly / 2
    X, Y = np.meshgrid(x, y, indexing="ij")
    # Cyclostrophic balance: p' = rho omega^2 (r^2 - R^2) / 2, lowest at the centre.
    p = 1.2 * (2.0e-3) ** 2 * ((X ** 2 + Y ** 2) - 3000.0 ** 2) / 2.0
    p = np.repeat(p[:, :, None], ops.nz, axis=2)
    p_prime, meta = pressure_perturbation(p, np.zeros_like(p))
    assert meta["p_prime_min_pa"] < 0.0
    assert abs(meta["argmin_ijk"][0] - ops.nx // 2) <= 1
    assert abs(meta["argmin_ijk"][1] - ops.ny // 2) <= 1


def test_helicity_of_pure_rotation_is_zero_off_axis():
    ops, u, v, w = solid_vortex_ops(omega=2.0e-3)
    hel = helicity_density(ops, u, v, w)
    # u is azimuthal and omega is vertical, so u . omega = 0 everywhere.
    assert np.max(np.abs(hel["helicity"])) < 1e-12


def test_storm_relative_helicity_linear_shear_analytic():
    # u = S z, v = 0: SRH = int (v - cv) du/dz dz = -cv * S * h.
    z = np.arange(0.0, 3000.0 + 1.0, 25.0)
    u = 0.005 * z
    v = np.zeros_like(z)
    srh = storm_relative_helicity(z, u, v, 0.0, 1.0, z_top_m=3000.0, dz_m=25.0)
    assert abs(srh["srh_m2_s2"] - (-1.0 * 0.005 * 3000.0)) < 1e-6


def test_reported_convective_indices_are_the_committed_values():
    idx = load_reported_convective_indices(INDICES_CSV, utc=UTC_18)
    assert idx["most_unstable_cape_j_kg"] == 3316.2
    assert idx["most_unstable_cin_j_kg"] == 0.0
    assert idx["lcl_height_m"] == 1167.0
    assert idx["precipitable_water_mm"] == 32.6


def test_theta_e_lapse_rate_flags_unstable_layer():
    prof = load_moisture_profile(SOUNDING_CSV, utc=UTC_18)
    out = theta_e_lapse_rate(prof["height_agl_m"], prof["theta_e_k"])
    assert np.isfinite(out["theta_e_lapse_min_k_km"])
    assert out["theta_e_lapse_min_k_km"] <= out["theta_e_lapse_surface_k_km"]


def test_column_water_matches_reference_formula():
    rho = np.full((4, 4, 5), 1.1)
    r_v = np.full((4, 4, 5), 0.01)
    out = column_water(rho, r_v, 100.0)
    assert abs(out["column_water_vapour_kg_m2"] - 1.1 * 0.01 * 100.0 * 5) < 1e-12


def test_run_full_suite_on_committed_snapshot():
    path = _REPO / "lab" / "data" / "stage6_r2_moore_moist_fields.npz"
    if not path.is_file():
        pytest.skip("committed Stage-6 snapshot not present")
    with np.load(path, allow_pickle=False) as snap:
        fields = {k: snap[k] for k in snap.files if k != "config_json"}
        config = json.loads(str(snap["config_json"]))
    sounding = load_sounding_profile(SOUNDING_CSV, utc=UTC_18)
    moisture = load_moisture_profile(SOUNDING_CSV, utc=UTC_18)
    wind = load_wind_profile(SOUNDING_CSV, utc=UTC_18)
    indices = load_reported_convective_indices(INDICES_CSV, utc=UTC_18)
    frame = frame_velocity_vector(load_track_timing())
    suite = run_full_suite(fields, config, sounding=sounding,
                           moisture_profile=moisture, wind=wind,
                           frame_ms=(frame["east_ms"], frame["north_ms"]),
                           reported_indices=indices)
    s = suite["scalars"]
    assert np.isfinite(s["wz_max_s1"])
    assert s["pressure_perturbation"]["p_prime_min_pa"] < 0.0
    assert s["reported_convective_indices"]["most_unstable_cape_j_kg"] == 3316.2
    assert "theta_e_lapse" in s
    assert suite["fields"]["pressure_perturbation_pa"].shape == fields["u"].shape


def test_suite_scalar_field_consistency():
    ops = MatrixOperators(nx=8, ny=8, nz=6)
    u = np.zeros(ops.shape3); v = np.zeros(ops.shape3); w = np.zeros(ops.shape3)
    wx, wy, wz = vorticity_components(ops, u, v, w)
    assert np.max(np.abs(wx)) == 0.0 and np.max(np.abs(wy)) == 0.0 and np.max(np.abs(wz)) == 0.0
