"""Tests for the tornado_assembly research package."""
from __future__ import annotations

import csv
import hashlib
import json
import math
import sys
from pathlib import Path

import pytest

PKG = Path(__file__).resolve().parents[1]
RESEARCH = PKG / "research"
DATA = PKG / "data"
PLOTS = PKG / "plots"
sys.path.insert(0, str(RESEARCH))

import common  # noqa: E402
from phi_funnel import continuity_residual, pressure_balance_residual  # noqa: E402


def load(name: str) -> dict:
    return json.loads((DATA / f"{name}.json").read_text(encoding="utf-8"))


def test_phi_attractor_radius_exact():
    assert common.R_FUNNEL == pytest.approx(common.PHI * common.R_CORE, rel=0, abs=1e-12)
    g = load("phi_funnel")["golden_geometry"]
    assert abs(g["R_funnel_over_R_core"] - common.PHI) < 1e-12
    assert g["ratio_error"] == 0.0
    assert abs(g["core_area_fraction"] - 1.0 / common.PHI ** 2) < 1e-12
    assert abs(g["annulus_area_fraction"] - 1.0 / common.PHI) < 1e-12
    assert abs(g["core_area_fraction"] + g["annulus_area_fraction"] - 1.0) < 1e-12
    assert abs(g["four_vortex_attractor"]["R1_over_R2"] - common.PHI) < 1e-12


def test_core_is_isolated_from_meridional_flow():
    phi = load("phi_funnel")
    m = phi["meridional_circulation"]
    assert m["updraft_axis_top_ms"] == 0.0
    assert m["u_r_ground_samples"]["r_core"]["u_r_ground_ms"] == 0.0
    assert m["updraft_annulus_midheight_max_ms"] > 0.0
    assert m["u_r_ground_samples"]["r_funnel"]["u_r_ground_ms"] < 0.0
    assert m["r_inflow_peak_over_R_funnel"] > 1.0


def test_continuity_and_cyclostrophic_balance():
    c = continuity_residual()
    assert c["divergence_rms_s1"] < 1e-6
    assert c["divergence_is_identically_zero"] is True
    p = pressure_balance_residual()
    assert p["max_relative_residual"] < 1e-6


def test_b_correction_and_screw_tensor_exact():
    b = common.B_CONST
    assert abs(b - 1.0 / (4.0 * math.pi + 2.0 * math.sqrt(3.0))) < 1e-15
    d = load("b_water")
    for key in ("baseline", "additive_minus_b", "multiplicative_1_minus_b", "exact_beta_45_mult"):
        n = d["nodes"][key]
        assert abs(n["trace_invariant"] - 2.0) < 1e-12
        assert 0.0 < n["chi"] <= 0.5 + 1e-12
        assert n["eta_lat"] > 0.0 and n["eta_heave"] > 0.0
    assert abs(d["nodes"]["additive_minus_b"]["n_res_kelvin"] - 3.0) < 0.02
    assert d["water_partition"]["additive"]["trunk_load_reduction_relative"] > 0.0
    assert d["water_partition"]["additive"]["vertical_redirect_gain_relative"] > 0.0
    flux = d["captured_water"]
    assert flux["water_mass_flux_kg_s"] > 0.0
    assert abs(flux["flux_closure_ratio_top_to_side"] - 1.0) < 1e-4


def test_all_block_invariants_pass():
    a = load("assembly_results")
    assert a["invariants_all_pass"] is True
    assert len(a["invariants"]) >= 13
    for name, check in a["invariants"].items():
        assert check["pass"], f"invariant failed: {name}"


def test_needle_bends_and_wall_geometry():
    n = load("needle_bends")
    e = n["epicyclic_response"]
    assert e["amplitudes"]["2"]["bend_amplitude_m"] > 0.0
    assert e["amplitudes"]["4"]["bend_amplitude_m"] > 0.0
    assert 0.0 < e["total_bend_over_R_core"] < 0.5
    assert e["wall_radius_min_m"] < common.R_CORE < e["wall_radius_max_m"]
    assert n["needle_geometry"]["total_needles"] == 120


def test_debris_trajectories_lift_and_clear_wall():
    d = load("screws_debris")
    classes = {s["class"] for s in d["trajectory_summaries"]}
    assert classes == {"dust", "sand", "soil_clod", "leaf_debris"}
    for s in d["trajectory_summaries"]:
        assert s["lifted"] is True
        assert s["height_max_m"] > d["particle_setup"]["pickup_height_m"] + 1.0
        assert s["wall_min_clearance_m"] is not None and s["wall_min_clearance_m"] >= 0.0
        assert 0.0 < s["parabola_fit"]["r_squared"] <= 1.0
        assert s["turns_around_trunk"] > 0.0
    assert d["outer_capture_dust"]["captured_inside_funnel"] is True
    assert d["outer_capture_dust"]["inward_displacement_m"] > 0.0
    rows = list(csv.DictReader((DATA / "particle_trajectories.csv").open(encoding="utf-8")))
    assert len(rows) >= 60
    assert all(float(r["wall_clearance_m"]) >= -1e-9 for r in rows if 0.0 <= float(r["z_m"]) <= common.H_TRUNK)


def test_rivets_heating_ordering():
    d = load("rivets_heating")
    cases = d["committed_headwind_cases"]
    for c in cases.values():
        assert c["u_relative_ms"] == pytest.approx(c["u_head_ms"] + common.V_MAX)
        assert c["temperature_rise_k"] > 0.0
        assert c["stagnation_pressure_pa"] > 0.0
        assert c["buoyant_updraft_over_trunk_ms"] > 0.0
    assert cases["sounding_bulk_shear_18z"]["temperature_rise_k"] > cases["surface_storm_relative_12z"]["temperature_rise_k"]


def test_comparison_is_honest_and_complete():
    rows = list(csv.DictReader((DATA / "comparison.csv").open(encoding="utf-8")))
    assert len(rows) == 16
    for r in rows:
        assert r["comparable"].lower() == "false"
        assert r["interpretation"].strip()
        assert r["status"].strip()
        try:
            float(r["model_value"])
        except ValueError:
            pytest.fail(f"non-numeric model value in {r['pair_id']}")


def test_empirical_reference_is_self_contained():
    ref = load("empirical_reference")
    ind = ref["indicators"]
    assert ind["spc_width_m"] == pytest.approx(1737.36)
    assert ind["ktlx_radial_abs_max_ms"] == pytest.approx(26.0)
    assert ind["cape_18z_j_kg"] == pytest.approx(3316.2)
    assert ind["bulk_shear_18z_ms"] == pytest.approx(26.493589533541854)
    assert ind["pwat_18z_mm"] == pytest.approx(32.6)
    for fname, meta in ref["copied_files"].items():
        p = DATA / "empirical_reference" / fname
        assert p.exists()
        assert meta["sha256"] == hashlib.sha256(p.read_bytes()).hexdigest()


def test_scaling_multipliers_and_catalog():
    s = load("scaling")
    base = s["base_scales"]
    assert base["BASE_LENGTH_M"] > 0
    assert base["BASE_WIDTH_M"] > 0
    moore = s["moore_anchor"]
    assert moore["lambda_L"] == pytest.approx(1.0, rel=1e-9)
    assert moore["lambda_W"] == pytest.approx(10.0, rel=1e-3)
    assert moore["lambda_r"] > 1.0
    cat = s["catalog"]
    assert cat["single_segment_tracks_used"] > 1000
    assert cat["monotonic_lambda_r_by_rating"] is True
    assert cat["spearman_rating_vs_lambda_r"] > 0.3
    rating = cat["rating_summary"]
    assert "0" in rating and "5" in rating
    assert rating["5"]["lambda_r_mean"] > rating["0"]["lambda_r_mean"]
    # scaled model preserves phi and b ratios
    ex = s["scaled_examples"]["lambda_10"]
    assert ex["R_funnel_over_R_core"] == pytest.approx(common.PHI)
    assert ex["lambda"] == 10.0
    assert ex["R_core_m"] == pytest.approx(10.0 * common.R_CORE)
    assert ex["V_max_ms"] == pytest.approx(10.0 * common.V_MAX)
    assert (DATA / "scaling_by_rating.csv").exists()
    assert (DATA / "scaling_catalog_sample.csv").exists()


def test_plots_and_docs_exist():
    for i in range(1, 7):
        matches = list(PLOTS.glob(f"0{i}_*.png"))
        assert len(matches) == 1, f"missing plot 0{i}"
        assert matches[0].stat().st_size > 10_000
    for name in ("README.md", "REPORT.md"):
        assert (PKG / name).stat().st_size > 1000
