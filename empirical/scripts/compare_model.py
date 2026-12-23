#!/usr/bin/env python3
"""Run the current reduced lab model and make a *descriptive* comparison.

No physical validation score is computed.  The current spectral prototype uses
periodic, dimensionless solver fields, while the empirical sample contains
radar radial observables, damage ratings, and point soundings.  This script
keeps those categories separate and records why a direct error metric is not
yet meaningful.
"""
from __future__ import annotations

import csv
import json
import math
import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
# The descriptive model diagnostics committed under data/curated/ were produced
# against the pre-unification laboratory snapshot, which is no longer part of
# the repository. The current lab/ solver dropped the `initial_condition` /
# `normalize_energy` configuration keys, so it is not drop-in compatible with
# this script. Point TORNADO_LAB_PATH at any solver snapshot to run against it.
if "TORNADO_LAB_PATH" not in os.environ:
    raise SystemExit(
        "compare_model.py reproduces the committed descriptive diagnostics and "
        "needs the original solver snapshot: set TORNADO_LAB_PATH to a lab "
        "snapshot directory (the pre-unification snapshot is no longer "
        "distributed)."
    )
LAB = Path(os.environ["TORNADO_LAB_PATH"])
CURATED = ROOT / "data" / "curated"


def read_json(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def write_json(path: Path, value) -> None:
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")


def write_csv(path: Path, rows: list[dict], fields: list[str]) -> None:
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def finite(value):
    try:
        result = float(value)
        return result if math.isfinite(result) else None
    except (TypeError, ValueError):
        return None


def build_empirical_indicators() -> list[dict]:
    reconciliation = read_json(CURATED / "moore_event_reconciliation.json")
    radar = read_json(CURATED / "ktlx_20130520_201643_summary.json")
    soundings = read_json(CURATED / "prepare_summary.json")["sounding_indices"]
    spc = read_json(CURATED / "moore_event_reconciliation.json")["checks"]
    rows: list[dict] = []

    def add(indicator, value, units, category, source, time="", caveat="", **extra):
        row = {
            "indicator": indicator, "value": value, "units": units,
            "category": category, "source": source, "time_utc": time,
            "caveat": caveat,
        }
        row.update(extra)
        rows.append(row)

    add("spc_whole_track_length", spc["spc_length_miles"], "miles", "damage_report",
        "SPC 2013 tornado CSV / om=451537", caveat="Official database path length; not a radar track.")
    add("spc_whole_track_length", spc["spc_length_miles"] * 1.609344, "km", "damage_report",
        "SPC 2013 tornado CSV / om=451537", caveat="Unit conversion of the database path length.")
    add("spc_whole_track_max_width", 1900.0, "yards", "damage_report",
        "SPC 2013 tornado CSV / om=451537", caveat="Maximum damage-path width; not funnel diameter.")
    add("spc_whole_track_max_width", 1900.0 * 0.9144, "m", "damage_report",
        "SPC 2013 tornado CSV / om=451537", caveat="Unit conversion; not a direct circulation-radius measurement.")
    add("spc_whole_track_max_damage_rating", "EF5", "EF category", "damage_rating",
        "SPC 2013 tornado CSV / om=451537", caveat="Damage-based rating; not a measured wind speed.")
    add("spc_whole_track_injuries", spc["spc_injuries"], "people", "damage_report",
        "SPC 2013 tornado CSV / om=451537", caveat="Impact statistic, not a physics observable.")
    add("spc_whole_track_fatalities", spc["spc_fatalities"], "people", "damage_report",
        "SPC 2013 tornado CSV / om=451537", caveat="Impact statistic, not a physics observable.")
    for segment in read_csv(CURATED / "moore_ncei_segments.csv"):
        add(f"ncei_{segment['EVENT_ID']}_damage_rating", segment["TOR_F_SCALE"], "EF category", "damage_rating",
            f"NCEI EVENT_ID {segment['EVENT_ID']} / {segment['CZ_NAME']}", segment["start_utc"],
            "County segment; do not count as a separate tornado or as a wind measurement.")
        add(f"ncei_{segment['EVENT_ID']}_path_length", float(segment["TOR_LENGTH"]), "miles", "damage_report",
            f"NCEI EVENT_ID {segment['EVENT_ID']}", segment["start_utc"], "County-segment path length.")
    for sweep in radar["sweeps"]:
        index = sweep["sweep_index"]
        time = radar["volume_start_utc"]
        z = sweep["fields"]["reflectivity"]
        if z["max"] is not None:
            add(f"ktlx_sweep{index}_reflectivity_max", z["max"], "dBZ", "radar_observation",
                "KTLX NEXRAD Level II volume 20130520_201643", time,
                "Radar reflectivity at finite beam height and pulse volume.", sweep_index=index)
        velocity = sweep["fields"]["velocity"]
        if velocity["valid_gates"]:
            abs_max = max(abs(velocity["min"]), abs(velocity["max"]))
            add(f"ktlx_sweep{index}_radial_velocity_abs_max", abs_max, "m/s radial", "radar_observation",
                "KTLX NEXRAD Level II volume 20130520_201643", time,
                "Not tangential wind, not 10-m/3-s wind; no dealiasing or storm-motion removal.", sweep_index=index)
        nyq = sweep["nyquist_velocity_m_s"]
        if nyq["mean"] is not None:
            add(f"ktlx_sweep{index}_nyquist_velocity", nyq["mean"], "m/s", "radar_metadata",
                "KTLX NEXRAD Level II volume 20130520_201643", time,
                "Nyquist velocity metadata; not a measured tornado wind.", sweep_index=index)
        counts = sweep["screening_counts_in_sample_range"]
        add(f"ktlx_sweep{index}_low_rho_high_reflectivity_screen_count",
            counts["rho_hv_lt_0_8_and_reflectivity_ge_20_dbz"], "gates", "radar_screening",
            "KTLX NEXRAD Level II volume 20130520_201643", time,
            "Screening count only; not a confirmed tornado debris signature.", sweep_index=index)
    for sounding in soundings:
        time = sounding["observation_utc"]
        source = "University of Wyoming station 72357 (Norman)"
        for key, label, units, category, caveat in [
            ("most_unstable_cape_j_kg", "most_unstable_CAPE", "J/kg", "environmental_observation", "Reported sounding index; not a tornado wind."),
            ("most_unstable_cin_j_kg", "most_unstable_CIN", "J/kg", "environmental_observation", "Reported sounding index with source sign convention."),
            ("bulk_wind_difference_0_6km_agl_m_s", "bulk_wind_difference_0_6km_AGL", "m/s", "derived_environmental_indicator", "Derived from observed wind vectors; not official SPC STP/SCP."),
            ("precipitable_water_mm", "precipitable_water", "mm", "environmental_observation", "Integrated sounding quantity."),
            ("lcl_height_m", "LCL_height", "m", "environmental_observation", "Reported lifting-condensation-level height."),
        ]:
            value = sounding.get(key)
            if value is not None:
                add(f"oun_{time[:13].replace(':', '')}_{label}", value, units, category, source, time, caveat)
    fields = ["indicator", "value", "units", "category", "source", "time_utc", "caveat", "sweep_index"]
    write_csv(CURATED / "empirical_indicators.csv", rows, fields)
    return rows


def run_lab() -> dict:
    if str(LAB) not in sys.path:
        sys.path.insert(0, str(LAB))
    from solver import DEFAULT_CONFIG, TornadoSimulation

    runs = {}
    base = {
        "grid": 16, "re": 20.0, "dt": 0.02, "steps": 25,
        "initial_condition": "phi", "normalize_energy": True,
        "seed": 424242,
    }
    configurations = {
        "phi_control": {**base, "mode": "control", "rotation": False, "gain": 0.0},
        "phi_gyre": {**base, "mode": "gyre", "rotation": True, "gain": 0.35},
    }
    for run_id, updates in configurations.items():
        config = dict(DEFAULT_CONFIG)
        steps = int(updates.pop("steps"))
        config.update(updates)
        simulation = TornadoSimulation(config)
        simulation.step(steps)
        state = simulation.state()
        exported = simulation.export_dict()
        final = dict(simulation.history[-1])
        final["speed_max_solver_units"] = state["fields"]["speed_max"]
        final["vorticity_max_solver_units"] = state["fields"]["vorticity_max"]
        runs[run_id] = {
            "config": dict(simulation.config),
            "steps": steps,
            "final_metrics": final,
            "state_fields": state["fields"],
            "export": exported,
        }
        (CURATED / f"model_{run_id}_history.csv").write_text(simulation.history_csv(), encoding="utf-8")
    payload = {
        "notice": "Reduced spectral research prototype; dimensionless periodic-box outputs, not a validated real-tornado forecast.",
        "physical_mapping": "none",
        "runs": runs,
    }
    write_json(CURATED / "model_baseline.json", payload)
    return payload


def model_diagnostic_rows(model: dict) -> list[dict]:
    rows = []
    for run_id, run in model["runs"].items():
        for key, value in run["final_metrics"].items():
            if isinstance(value, (int, float)) and math.isfinite(float(value)):
                rows.append({
                    "run_id": run_id, "metric": key, "value": value,
                    "units": "solver_units_or_dimensionless",
                    "category": "model_output",
                    "scope": "reduced spectral prototype; no calibrated physical units",
                })
    write_csv(CURATED / "model_diagnostics.csv", rows,
              ["run_id", "metric", "value", "units", "category", "scope"])
    return rows


def make_comparison(model: dict) -> list[dict]:
    radar = read_json(CURATED / "ktlx_20130520_201643_summary.json")
    reconciliation = read_json(CURATED / "moore_event_reconciliation.json")["checks"]
    sounding = read_json(CURATED / "prepare_summary.json")["sounding_indices"][-1]
    gyre = model["runs"]["phi_gyre"]["final_metrics"]
    velocity = next(s for s in radar["sweeps"] if s["sweep_index"] == 1)["fields"]["velocity"]
    radial_max = max(abs(velocity["min"]), abs(velocity["max"])) if velocity["valid_gates"] else None
    rows = []

    def add(name, empirical, empirical_units, model_value, model_units, reason):
        rows.append({
            "comparison": name,
            "empirical_value": empirical,
            "empirical_units": empirical_units,
            "model_value": model_value,
            "model_units": model_units,
            "comparable": "false",
            "reason": reason,
        })

    add("damage_rating_vs_vorticity", reconciliation["maximum_ef_rating"], "EF category",
        gyre["vorticity_max"], "solver units", "EF is inferred from damage; model vorticity is dimensionless and not an EF-scale wind.")
    add("radar_radial_velocity_vs_model_speed", radial_max, "m/s radial",
        gyre["speed_max_solver_units"], "solver units", "Radar measures beam-projected velocity at finite height/range; the model has no calibrated m/s or geographic mapping.")
    add("damage_path_length_vs_periodic_geometry", reconciliation["spc_length_miles"] * 1.609344, "km",
        "not mapped", "periodic solver domain", "A geographic damage path cannot be compared directly with a periodic-box vortex seed.")
    add("sounding_CAPE_vs_model_energy", sounding.get("most_unstable_cape_j_kg"), "J/kg",
        gyre["energy"], "solver units", "A point sounding is environmental context, not a complete 3D initial/boundary condition or energy calibration.")
    add("sounding_bulk_shear_vs_model_enstrophy", sounding.get("bulk_wind_difference_0_6km_agl_m_s"), "m/s",
        gyre["enstrophy"], "solver units", "Bulk shear is an environmental profile diagnostic; enstrophy is a dimensionless model diagnostic.")
    add("model_divergence", "no empirical target", "not applicable", gyre["divergence_max"], "solver units",
        "Reported as a numerical diagnostic only; it is not evidence of real-tornado validation.")
    write_csv(CURATED / "descriptive_comparison.csv", rows,
              ["comparison", "empirical_value", "empirical_units", "model_value", "model_units", "comparable", "reason"])
    manifest = {
        "status": "descriptive_only__physical_validation_not_possible_with_current_mapping",
        "validation_claim": False,
        "model_scope": "Current reduced spectral/phi-gyre prototype; periodic dimensionless fields.",
        "empirical_scope": "Radar radial observations, EF damage records, and observed environmental soundings are separate inputs.",
        "rows": rows,
        "required_before_a_physical_error_metric": [
            "A documented coordinate transform and storm-motion/translation model.",
            "A radar forward operator including range, pulse volume, beam height, radial projection, Nyquist/aliasing treatment, and quality control.",
            "A separately labelled damage-forward model if EF ratings are to be compared with simulated winds.",
            "A sounding/reanalysis-to-initial/boundary-condition procedure with uncertainties.",
            "A full-scale, physically scaled convective/tornado solver and convergence study; the current reduced prototype does not supply one.",
        ],
        "files": {
            "empirical_indicators": "data/curated/empirical_indicators.csv",
            "model_baseline": "data/curated/model_baseline.json",
            "model_diagnostics": "data/curated/model_diagnostics.csv",
            "comparison": "data/curated/descriptive_comparison.csv",
        },
    }
    # Preserve the Stage-6 coupled-pair block written by the R3 driver
    # (the pipeline task `r2_r3` owns that section; the descriptive-era
    # rows above are independent of it).
    try:
        existing = read_json(CURATED / "comparison_manifest.json")
        if "stage6_coupled_pairs" in existing:
            manifest["stage6_coupled_pairs"] = existing["stage6_coupled_pairs"]
    except FileNotFoundError:
        pass
    write_json(CURATED / "comparison_manifest.json", manifest)
    mapping_template = {
        "status": "template_only_not_a_mapping",
        "coordinate_transform": {"required": True, "value": None},
        "storm_translation": {"required": True, "value": None},
        "radar_forward_operator": {"required": True, "value": None},
        "damage_forward_model": {"required": True, "value": None},
        "environment_initial_boundary_condition": {"required": True, "value": None},
        "physical_scaling": {"required": True, "value": None},
        "note": "Do not fill these fields by equating EF winds with radial radar velocity or by rescaling the reduced model arbitrarily.",
    }
    write_json(CURATED / "physical_mapping_template.json", mapping_template)
    return rows


def read_csv(path: Path) -> list[dict]:
    with path.open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def main() -> None:
    CURATED.mkdir(parents=True, exist_ok=True)
    empirical = build_empirical_indicators()
    model = run_lab()
    diagnostics = model_diagnostic_rows(model)
    comparison = make_comparison(model)
    print(json.dumps({
        "empirical_indicator_rows": len(empirical),
        "model_runs": list(model["runs"]),
        "model_diagnostic_rows": len(diagnostics),
        "descriptive_comparison_rows": len(comparison),
        "status": "descriptive only; no physical validation score",
        "outputs": str(CURATED),
    }, indent=2))


if __name__ == "__main__":
    main()
