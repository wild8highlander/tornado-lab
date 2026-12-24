#!/usr/bin/env python3
"""Assemble the tornado blocks, check invariants and compare with committed data.

The structural model is built first (blocks 1-5).  Only after that do we load
the committed empirical sample (Newcastle-Moore 2013-05-20, KTLX radar,
Norman soundings, SPC catalog) and place the numbers side by side.  Every
pair is flagged ``comparable`` with an explicit status and reason; heterogeneous
quantities are never treated as validation.

Run: ``python3 research/tornado_assembly/research/assemble_compare.py``
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (  # noqa: E402
    B_CONST,
    DATA_DIR,
    DURATION_S,
    H_TRUNK,
    PHI,
    PLOTS_DIR,
    R_CORE,
    R_FUNNEL,
    REPO_ROOT,
    V_MAX,
    ensure_dirs,
    write_csv,
    write_json,
)

EMPIRICAL_SOURCES = (
    "empirical/data/curated/moore_spc_whole_track.csv",
    "empirical/data/curated/moore_event_reconciliation.json",
    "empirical/data/curated/empirical_indicators.csv",
    "empirical/data/curated/ktlx_20130520_201643_summary.json",
    "empirical/data/curated/tornado_catalog_summary.json",
    "empirical/data/curated/moore_soundings.csv",
)


def load_blocks() -> dict:
    names = ("phi_funnel", "needle_bends", "b_water", "rivets_heating", "screws_debris")
    out = {}
    for n in names:
        path = DATA_DIR / f"{n}.json"
        if not path.exists():
            raise FileNotFoundError(f"missing block output {path}; run the block script first")
        out[n] = json.loads(path.read_text(encoding="utf-8"))
    return out


def read_empirical(blocks: dict) -> dict:
    """Load the committed empirical sample and make a self-contained copy."""
    ref_dir = DATA_DIR / "empirical_reference"
    ref_dir.mkdir(parents=True, exist_ok=True)
    copied = {}
    for rel in EMPIRICAL_SOURCES:
        src = REPO_ROOT / rel
        if src.exists():
            dst = ref_dir / src.name
            shutil.copy2(src, dst)
            copied[src.name] = {
                "source_path": rel,
                "sha256": hashlib.sha256(dst.read_bytes()).hexdigest(),
            }
        else:
            copied[Path(rel).name] = {"source_path": rel, "sha256": None, "missing": True}

    def load_json(name: str) -> dict:
        p = ref_dir / name
        return json.loads(p.read_text(encoding="utf-8")) if p.exists() else {}

    def load_csv(name: str) -> list[dict]:
        p = ref_dir / name
        if not p.exists():
            return []
        with p.open(newline="", encoding="utf-8") as fh:
            return list(csv.DictReader(fh))

    track = load_csv("moore_spc_whole_track.csv")
    track = track[0] if track else {}
    ind = load_csv("empirical_indicators.csv")
    indicators = {}
    for row in ind:
        key = row.get("indicator", "")
        if key:
            indicators.setdefault(key, row)
            indicators[f"{key}__{row.get('units', '')}"] = row

    def pick(name: str, units: str | None = None) -> float | str | None:
        if units is not None:
            row = indicators.get(f"{name}__{units}")
        else:
            row = indicators.get(name)
        if not row:
            return None
        v = row.get("value")
        try:
            return float(v)
        except (TypeError, ValueError):
            return v

    sound = load_csv("moore_soundings.csv")
    ktlx = load_json("ktlx_20130520_201643_summary.json")
    cat = load_json("tornado_catalog_summary.json")
    recon = load_json("moore_event_reconciliation.json")
    reference = {
        "provenance": "committed repository data copied for a self-contained package; sources unchanged",
        "copied_files": copied,
        "moore_track": {
            "om": track.get("om"),
            "mag": track.get("mag"),
            "length_km": float(track["length_km"]) if track.get("length_km") else None,
            "width_m": float(track["width_m"]) if track.get("width_m") else None,
            "start_utc": track.get("start_utc"),
            "end_utc": track.get("end_utc"),
        },
        "reconciliation": recon.get("checks", {}),
        "indicators": {
            "spc_width_m": pick("spc_whole_track_max_width", "m"),
            "spc_width_yards": pick("spc_whole_track_max_width", "yards"),
            "spc_length_km": pick("spc_whole_track_length", "km"),
            "spc_length_miles": pick("spc_whole_track_length", "miles"),
            "spc_rating": pick("spc_whole_track_max_damage_rating"),
            "ktlx_reflectivity_max_dbz": pick("ktlx_sweep0_reflectivity_max", "dBZ"),
            "ktlx_radial_abs_max_ms": pick("ktlx_sweep1_radial_velocity_abs_max", "m/s radial"),
            "ktlx_nyquist_velocity_ms": pick("ktlx_sweep1_nyquist_velocity", "m/s"),
            "cape_12z_j_kg": pick("oun_2013-05-20T12_most_unstable_CAPE", "J/kg"),
            "cape_18z_j_kg": pick("oun_2013-05-20T18_most_unstable_CAPE", "J/kg"),
            "bulk_shear_12z_ms": pick("oun_2013-05-20T12_bulk_wind_difference_0_6km_AGL", "m/s"),
            "bulk_shear_18z_ms": pick("oun_2013-05-20T18_bulk_wind_difference_0_6km_AGL", "m/s"),
            "pwat_12z_mm": pick("oun_2013-05-20T12_precipitable_water", "mm"),
            "pwat_18z_mm": pick("oun_2013-05-20T18_precipitable_water", "mm"),
        },
        "ktlx_volume": {
            "start_utc": ktlx.get("volume_start_utc"),
            "beam_height_note": ("Level II radial velocity is beam-projected at finite range, "
                                 "pulse volume and beam height; not tangential wind."),
            "limitations": ktlx.get("limitations", []),
        },
        "catalog": {
            "actual_rows": cat.get("actual_rows"),
            "violent_records": cat.get("violent_records"),
            "mag5_records": cat.get("mag5_records"),
            "year_min": cat.get("year_min"),
            "year_max": cat.get("year_max"),
            "limitations": cat.get("limitations", []),
        },
        "soundings_rows": len(sound),
    }
    write_json(DATA_DIR / "empirical_reference.json", reference)
    return reference


def comparison_rows(blocks: dict, emp: dict) -> list[dict]:
    phi = blocks["phi_funnel"]
    needles = blocks["needle_bends"]
    bwater = blocks["b_water"]
    rivets = blocks["rivets_heating"]
    debris = blocks["screws_debris"]
    ind = emp["indicators"]
    cat = emp["catalog"]
    rec = emp["reconciliation"]

    d_center = phi["base_vortex"]["pressure_deficit_center_pa"]
    d_core = phi["base_vortex"]["pressure_deficit_core_edge_pa"]
    d_funnel = phi["base_vortex"]["pressure_deficit_funnel_pa"]
    d_ann = phi["base_vortex"]["pressure_difference_annulus_pa"]
    merid = phi["meridional_circulation"]
    cont = merid["continuity_check"]
    pbal = phi["pressure_balance_check"]["max_relative_residual"]
    add = bwater["nodes"]["additive_minus_b"]
    base = bwater["nodes"]["baseline"]
    wp_add = bwater["water_partition"]["additive"]
    wp_split_add = bwater["water_partition"]["additive_minus_b"]
    wp_base = bwater["water_partition"]["baseline"]
    rv18 = rivets["committed_headwind_cases"]["sounding_bulk_shear_18z"]
    rv12 = rivets["committed_headwind_cases"]["sounding_bulk_shear_12z"]
    rvsurf = rivets["committed_headwind_cases"]["surface_storm_relative_12z"]
    cape18_k = rivets["cape_context"]["CAPE_over_cp_18z_k"]
    cape12_k = rivets["cape_context"]["CAPE_over_cp_12z_k"]
    water = bwater["captured_water"]
    dust = next(s for s in debris["trajectory_summaries"] if s["class"] == "dust")
    sand = next(s for s in debris["trajectory_summaries"] if s["class"] == "sand")
    soil = next(s for s in debris["trajectory_summaries"] if s["class"] == "soil_clod")
    leaf = next(s for s in debris["trajectory_summaries"] if s["class"] == "leaf_debris")
    far = debris["outer_capture_dust"]
    amp2 = needles["epicyclic_response"]["amplitudes"]["2"]
    amp4 = needles["epicyclic_response"]["amplitudes"]["4"]

    rows = [
        {
            "pair_id": "P01",
            "aspect": "funnel diameter vs maximum damage-path width",
            "model_value": 2.0 * R_FUNNEL,
            "model_units": "m (2 R_funnel)",
            "empirical_value": ind["spc_width_m"],
            "empirical_units": "m (maximum damage-path width)",
            "empirical_source": "SPC 2013 tornado CSV / om=451537, curated",
            "comparable": False,
            "status": "not_like_for_like",
            "relation_or_ratio": None,
            "interpretation": ("Damage-path width is an impact swath, not a funnel diameter; "
                               "no ratio is used as validation."),
        },
        {
            "pair_id": "P02",
            "aspect": "funnel radius / core radius exact phi ratio",
            "model_value": phi["golden_geometry"]["R_funnel_over_R_core"],
            "model_units": "dimensionless",
            "empirical_value": None,
            "empirical_units": None,
            "empirical_source": None,
            "comparable": False,
            "status": "model_algebra_only",
            "relation_or_ratio": None,
            "interpretation": ("Exact golden-ratio geometry: R_funnel = phi R_core, error "
                               f"{phi['golden_geometry']['ratio_error']:.1e}; the curated data contain no direct core/funnel radius pair."),
        },
        {
            "pair_id": "P03",
            "aspect": "core area fraction of the funnel",
            "model_value": phi["golden_geometry"]["core_area_fraction"],
            "model_units": "fraction of funnel area",
            "empirical_value": None,
            "empirical_units": None,
            "empirical_source": None,
            "comparable": False,
            "status": "model_algebra_only",
            "relation_or_ratio": None,
            "interpretation": ("Core covers 1/phi^2 = 0.381966 and the annulus 1/phi = 0.618034; "
                               "the core is not the whole tornado, so annular inflow can lift debris."),
        },
        {
            "pair_id": "P04",
            "aspect": "maximum tangential wind vs KTLX radial velocity maximum",
            "model_value": V_MAX,
            "model_units": "m/s (tangential V_max at R_core)",
            "empirical_value": ind["ktlx_radial_abs_max_ms"],
            "empirical_units": "m/s (beam-projected radial magnitude)",
            "empirical_source": "KTLX 20130520_201643 sweep 1, curated indicator",
            "comparable": False,
            "status": "not_like_for_like",
            "relation_or_ratio": (V_MAX / ind["ktlx_radial_abs_max_ms"]) if ind["ktlx_radial_abs_max_ms"] else None,
            "interpretation": ("Radial velocity is not tangential wind and is not de-aliased or "
                               "storm-motion removed; V_max is the Rankine scale anchor, not fitted to radar."),
        },
        {
            "pair_id": "P05",
            "aspect": "ground inflow maximum vs 0-6 km bulk wind difference",
            "model_value": merid["u_in_ground_max_ms"],
            "model_units": "m/s (annular inflow closure)",
            "empirical_value": ind["bulk_shear_18z_ms"],
            "empirical_units": "m/s (0-6 km bulk shear, 18Z)",
            "empirical_source": "University of Wyoming Norman 72357 sounding, committed indicator",
            "comparable": False,
            "status": "not_like_for_like",
            "relation_or_ratio": (merid["u_in_ground_max_ms"] / ind["bulk_shear_18z_ms"])
            if ind["bulk_shear_18z_ms"] else None,
            "interpretation": ("Bulk shear is an environmental profile diagnostic; the model inflow is a declared "
                               "violent-tornado closure, not a sounding-derived value."),
        },
        {
            "pair_id": "P06",
            "aspect": "annular updraft vs radar radial speed",
            "model_value": merid["updraft_annulus_midheight_max_ms"],
            "model_units": "m/s (annulus updraft at H/2)",
            "empirical_value": ind["ktlx_radial_abs_max_ms"],
            "empirical_units": "m/s radial",
            "empirical_source": "KTLX 20130520_201643 sweep 1, curated indicator",
            "comparable": False,
            "status": "not_like_for_like",
            "relation_or_ratio": None,
            "interpretation": ("The model updraft lives in the annulus; KTLX radial speed is a projected "
                               "beam measurement at finite height. No direct validation is claimed."),
        },
        {
            "pair_id": "P07",
            "aspect": "annular updraft vs KTLX reflectivity / debris screen",
            "model_value": merid["updraft_annulus_midheight_max_ms"],
            "model_units": "m/s updraft",
            "empirical_value": ind["ktlx_reflectivity_max_dbz"],
            "empirical_units": "dBZ reflectivity",
            "empirical_source": "KTLX 20130520_201643 sweep 0/1, curated indicator",
            "comparable": False,
            "status": "different_observable",
            "relation_or_ratio": None,
            "interpretation": ("Reflectivity is a hydrometeor/debris backscatter measure, not a velocity; "
                               "no conversion is attempted."),
        },
        {
            "pair_id": "P08",
            "aspect": "cyclostrophic pressure deficit",
            "model_value": d_center,
            "model_units": "Pa (center deficit)",
            "empirical_value": None,
            "empirical_units": None,
            "empirical_source": None,
            "comparable": False,
            "status": "model_algebra_only",
            "relation_or_ratio": None,
            "interpretation": (f"Rankine cyclostrophic identity residual {pbal:.2e}; no direct in-situ pressure "
                               f"deficit exists in the curated sample. Annulus difference is {d_ann:.1f} Pa."),
        },
        {
            "pair_id": "P09",
            "aspect": "trunk duration anchor vs SPC event window",
            "model_value": DURATION_S,
            "model_units": "s (declared scale anchor)",
            "empirical_value": 39.0 * 60.0,
            "empirical_units": "s (39 min from 19:56-20:35 UTC)",
            "empirical_source": "SPC whole-track window / reconciliation checks",
            "comparable": False,
            "status": "input_anchor_not_prediction",
            "relation_or_ratio": None,
            "interpretation": ("Duration is a committed scale anchor used to set the comparison window; "
                               "it is not a model prediction."),
        },
        {
            "pair_id": "P10",
            "aspect": "captured water flux",
            "model_value": water["water_mass_flux_kg_s"],
            "model_units": "kg/s (declared q_cond = 1 g/kg)",
            "empirical_value": ind["pwat_18z_mm"],
            "empirical_units": "mm precipitable water",
            "empirical_source": "Norman 18Z sounding, committed indicator",
            "comparable": False,
            "status": "not_like_for_like",
            "relation_or_ratio": None,
            "interpretation": ("Precipitable water is a column-integrated vapour depth, not a mass flux; "
                               "the water flux depends on the declared condensate closure."),
        },
        {
            "pair_id": "P11",
            "aspect": "b-correction trunk water-load reduction",
            "model_value": wp_add["trunk_load_reduction_relative"] * 100.0,
            "model_units": "% relative to baseline screw",
            "empirical_value": None,
            "empirical_units": None,
            "empirical_source": None,
            "comparable": False,
            "status": "model_algebra_and_closure",
            "relation_or_ratio": None,
            "interpretation": ("Additive b-node lowers lateral trunk water share from "
                               f"{wp_base['lateral_trunk_fraction']:.4f} to {wp_split_add['lateral_trunk_fraction']:.4f} "
                               f"and raises resonant-band concentration {wp_add['resonant_band_concentration_gain']:.3f}x."),
        },
        {
            "pair_id": "P12",
            "aspect": "friction heating vs CAPE/cp temperature scale",
            "model_value": rv18["temperature_rise_k"],
            "model_units": "K (rivet friction heating, 18Z shear headwind)",
            "empirical_value": cape18_k,
            "empirical_units": "K (CAPE/cp, 18Z)",
            "empirical_source": "Norman 18Z sounding CAPE 3316.2 J/kg",
            "comparable": False,
            "status": "different_thermodynamic_scale",
            "relation_or_ratio": rv18["temperature_rise_k"] / cape18_k,
            "interpretation": ("Friction heating (recovery temperature) is local and mechanical; CAPE/cp is a "
                               "parcel buoyancy scale. The ratio is context only."),
        },
        {
            "pair_id": "P13",
            "aspect": "rivet stagnation pressure vs vortex dynamic pressure",
            "model_value": rv18["stagnation_pressure_pa"],
            "model_units": "Pa (0.5 rho U_rel^2, 18Z shear)",
            "empirical_value": None,
            "empirical_units": None,
            "empirical_source": None,
            "comparable": False,
            "status": "model_algebra_and_closure",
            "relation_or_ratio": rv18["stagnation_to_vortex_pressure_ratio"],
            "interpretation": ("U_rel = U_head + V_max is an opposing-headwind closure; no stagnation pressure "
                               "measurement exists in the sample."),
        },
        {
            "pair_id": "P14",
            "aspect": "debris lifting: dust/sand/soil clod/leaf debris",
            "model_value": max(dust["height_max_m"], sand["height_max_m"], soil["height_max_m"], leaf["height_max_m"]),
            "model_units": "m (maximum trajectory height)",
            "empirical_value": None,
            "empirical_units": None,
            "empirical_source": None,
            "comparable": False,
            "status": "model_only_lagrangian",
            "relation_or_ratio": None,
            "interpretation": ("All four classes are lifted in the annulus and clear the bent wall; surface pickup "
                               f"is a declared launch at z = {debris['particle_setup']['pickup_height_m']:.0f} m, "
                               "not a resolved saltation process. Outer dust is drawn from 1.15 R_funnel."),
        },
        {
            "pair_id": "P15",
            "aspect": "single structural case vs SPC violent-tornado catalog",
            "model_value": 1,
            "model_units": "model case",
            "empirical_value": cat["violent_records"],
            "empirical_units": "violent records (1950-2025 catalog)",
            "empirical_source": "SPC actual tornado catalog summary",
            "comparable": False,
            "status": "different_scope",
            "relation_or_ratio": None,
            "interpretation": (f"Catalog: {cat['actual_rows']} tracks, {cat['mag5_records']} F5/EF5, "
                               f"{cat['violent_records']} violent; this package models one structural case and "
                               "does not claim statistical agreement."),
        },
        {
            "pair_id": "P16",
            "aspect": "needle wall bends (harmonic m=2, m=4)",
            "model_value": amp2["bend_amplitude_m"] + amp4["bend_amplitude_m"],
            "model_units": "m (sum of bend amplitudes)",
            "empirical_value": None,
            "empirical_units": None,
            "empirical_source": None,
            "comparable": False,
            "status": "model_algebra_only",
            "relation_or_ratio": None,
            "interpretation": (f"Pressure harmonics from the four-vortex phi attractor give xi_2 = {amp2['bend_amplitude_m']:.2f} m "
                               f"and xi_4 = {amp4['bend_amplitude_m']:.2f} m; no direct measured trunk-shape harmonic exists."),
        },
    ]
    return rows


def build_report() -> dict:
    ensure_dirs()
    blocks = load_blocks()
    emp = read_empirical(blocks)
    phi = blocks["phi_funnel"]
    needles = blocks["needle_bends"]
    bwater = blocks["b_water"]
    debris = blocks["screws_debris"]
    rivets = blocks["rivets_heating"]

    checks = {}

    def add(name: str, ok: bool, detail) -> None:
        checks[name] = {"pass": bool(ok), "detail": detail}

    g = phi["golden_geometry"]
    add("phi_radius_exact", abs(g["R_funnel_over_R_core"] - PHI) < 1e-12,
        {"R_funnel_over_R_core": g["R_funnel_over_R_core"], "error": g["ratio_error"]})
    add("phi_area_partition", abs(g["core_area_fraction"] - 1.0 / PHI ** 2) < 1e-12
        and abs(g["annulus_area_fraction"] - 1.0 / PHI) < 1e-12
        and abs(g["core_area_fraction"] + g["annulus_area_fraction"] - 1.0) < 1e-12,
        {"core": g["core_area_fraction"], "annulus": g["annulus_area_fraction"]})
    four = g["four_vortex_attractor"]
    add("four_vortex_phi_ratio", abs(four["R1_over_R2"] - PHI) < 1e-12,
        {"R1_over_R2": four["R1_over_R2"], "error": four["ratio_error"]})
    add("cyclostrophic_balance", phi["pressure_balance_check"]["max_relative_residual"] < 1e-6,
        phi["pressure_balance_check"])
    cont = phi["meridional_circulation"]["continuity_check"]
    add("continuity_check", cont["divergence_rms_s1"] < 1e-6 and cont["divergence_is_identically_zero"],
        {"rms_s1": cont["divergence_rms_s1"], "max_s1": cont["divergence_max_s1"], "scheme": cont["scheme"]})
    add("core_isolation", phi["meridional_circulation"]["updraft_axis_top_ms"] == 0.0
        and phi["meridional_circulation"]["u_r_ground_samples"]["r_core"]["u_r_ground_ms"] == 0.0,
        {"w_axis_top_ms": phi["meridional_circulation"]["updraft_axis_top_ms"]})
    b = B_CONST
    add("b_const_exact", abs(b - 1.0 / (4.0 * math.pi + 2.0 * math.sqrt(3.0))) < 1e-15,
        {"b": b, "one_over_b": 1.0 / b})
    screw_nodes = {k: v for k, v in bwater["nodes"].items() if isinstance(v, dict) and "trace_invariant" in v}
    trace_ok = all(abs(v["trace_invariant"] - 2.0) < 1e-12 for v in screw_nodes.values())
    add("screw_trace_invariant", trace_ok,
        {k: v["trace_invariant"] for k, v in screw_nodes.items()})
    add("b_additive_resonance", abs(bwater["nodes"]["additive_minus_b"]["n_res_kelvin"] - 3.0) < 0.02,
        {"n_res_add": bwater["nodes"]["additive_minus_b"]["n_res_kelvin"],
         "n_res_baseline": bwater["nodes"]["baseline"]["n_res_kelvin"]})
    add("water_partition_conserves_flux",
        abs(bwater["water_partition"]["baseline"]["vertical_redirect_fraction"]
            + bwater["water_partition"]["baseline"]["lateral_trunk_fraction"] - 1.0) < 1e-12,
        bwater["captured_water"]["flux_closure_ratio_top_to_side"])
    add("particles_lifted_and_clear_wall",
        all(s["lifted"] and (s["wall_min_clearance_m"] or -1.0) >= 0.0 for s in debris["trajectory_summaries"]),
        {s["class"]: {"lifted": s["lifted"], "clearance_m": s["wall_min_clearance_m"]}
         for s in debris["trajectory_summaries"]})
    add("needle_bends_finite", needles["epicyclic_response"]["total_bend_over_R_core"] < 0.5,
        {"total_bend_m": needles["epicyclic_response"]["total_bend_m"],
         "wall_radius_min_m": needles["epicyclic_response"]["wall_radius_min_m"],
         "wall_radius_max_m": needles["epicyclic_response"]["wall_radius_max_m"]})
    add("rivets_finite", all(c["temperature_rise_k"] > 0 and c["stagnation_pressure_pa"] > 0
                             for c in rivets["committed_headwind_cases"].values()),
        {k: c["temperature_rise_k"] for k, c in rivets["committed_headwind_cases"].items()})

    rows = comparison_rows(blocks, emp)
    write_csv(DATA_DIR / "comparison.csv", rows)

    summary = {
        "package": "tornado_assembly",
        "status": "structural reduced-order assembly plus honest empirical comparison",
        "blocks": {
            "phi_funnel": "data/phi_funnel.json",
            "needle_bends": "data/needle_bends.json",
            "b_water": "data/b_water.json",
            "rivets_heating": "data/rivets_heating.json",
            "screws_debris": "data/screws_debris.json",
            "particle_trajectories": "data/particle_trajectories.csv",
            "particle_capture_sweep": "data/particle_capture_sweep.csv",
            "empirical_reference": "data/empirical_reference.json",
            "comparison": "data/comparison.csv",
        },
        "key_numbers": {
            "R_core_m": R_CORE,
            "R_funnel_m": R_FUNNEL,
            "R_funnel_over_R_core": g["R_funnel_over_R_core"],
            "core_area_fraction": g["core_area_fraction"],
            "annulus_area_fraction": g["annulus_area_fraction"],
            "H_trunk_m": H_TRUNK,
            "V_max_ms": V_MAX,
            "pressure_deficit_center_pa": phi["base_vortex"]["pressure_deficit_center_pa"],
            "pressure_deficit_funnel_pa": phi["base_vortex"]["pressure_deficit_funnel_pa"],
            "continuity_rms_s1": cont["divergence_rms_s1"],
            "cyclostrophic_max_relative_residual": phi["pressure_balance_check"]["max_relative_residual"],
            "b_const": b,
            "needle_bend_m2_m": needles["epicyclic_response"]["amplitudes"]["2"]["bend_amplitude_m"],
            "needle_bend_m4_m": needles["epicyclic_response"]["amplitudes"]["4"]["bend_amplitude_m"],
            "screw_pitch_additive_m": bwater["nodes"]["additive_minus_b"]["pitch_m"],
            "water_flux_kg_s": bwater["captured_water"]["water_mass_flux_kg_s"],
            "trunk_load_reduction_additive": bwater["water_partition"]["additive"]["trunk_load_reduction_relative"],
            "rivet_dT_18z_k": rivets["committed_headwind_cases"]["sounding_bulk_shear_18z"]["temperature_rise_k"],
        },
        "invariants": checks,
        "invariants_all_pass": all(c["pass"] for c in checks.values()),
        "comparison": {
            "rows": len(rows),
            "comparable_true": sum(1 for r in rows if r["comparable"]),
            "comparable_false": sum(1 for r in rows if not r["comparable"]),
            "note": ("All physical pairs are marked not like-for-like because the committed empirical sample "
                     "is damage, radar and sounding data, not funnel-scale velocity/pressure measurements. "
                     "The structural model is assembled first; empirical numbers are context, not tuning targets."),
        },
        "model_notes": [
            "No DNS/LES validation is claimed; this is a reduced-order analytic/Lagrangian structural package.",
            "All empirical inputs are committed repository files copied under data/empirical_reference/.",
            "Structural geometry is dimensionless/golden; Moore-2013 R_core and V_max are scale anchors only.",
        ],
    }
    write_json(DATA_DIR / "assembly_results.json", summary)
    print(f"assemble_compare: invariants pass={summary['invariants_all_pass']} ({len(checks)} checks)")
    failed = [k for k, v in checks.items() if not v["pass"]]
    if failed:
        print("FAILED:", failed)
    print(f"assemble_compare: comparison rows={len(rows)}, comparable_true={summary['comparison']['comparable_true']}")
    print(f"assemble_compare: copied empirical files={len(emp['copied_files'])}")
    return summary


if __name__ == "__main__":
    build_report()
