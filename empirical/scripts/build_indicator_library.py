#!/usr/bin/env python3
"""Create a long-form empirical/model indicator library and coverage matrix.

The library deliberately keeps categories and physical comparability separate.
It does not turn damage ratings, radial radar velocity, or reduced-model
outputs into a common tornado-wind target.
"""
from __future__ import annotations

import csv
import json
import math
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CURATED = ROOT / "data" / "curated"


def read_json(name: str):
    return json.loads((CURATED / name).read_text(encoding="utf-8"))


def read_csv(name: str) -> list[dict]:
    with (CURATED / name).open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def write_csv(path: Path, rows: list[dict], fields: list[str]) -> None:
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: "" if row.get(key) is None else row.get(key, "") for key in fields})


def write_json(path: Path, value) -> None:
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")


def main() -> None:
    rows: list[dict] = []

    def add(event_key: str, category: str, indicator: str, value, units: str = "", time_utc: str = "",
            source: str = "", scope: str = "", caveat: str = "", case_name: str = "",
            empirical_value=None, model_value=None, physical_comparable: str = ""):
        rows.append({
            "indicator_id": f"IND{len(rows) + 1:05d}", "event_key": event_key, "case_name": case_name,
            "category": category, "indicator": indicator, "value": value, "units": units,
            "time_utc": time_utc, "source": source, "scope": scope, "caveat": caveat,
            "empirical_value": empirical_value, "model_value": model_value,
            "physical_comparable": physical_comparable,
        })

    catalog = read_json("tornado_catalog_summary.json")
    catalog_event = "CATALOG:SPC_ACTUAL_1950_2025"
    catalog_source = "https://www.spc.noaa.gov/wcm/data/1950-2025_actual_tornadoes.csv"
    aggregate = [
        ("record_count", catalog["actual_rows"], "records", "Single-track source records"),
        ("raw_segment_record_count", catalog["raw_segment_rows"], "records", "Raw dump includes segments; kept separate"),
        ("mag_known_records", catalog["mag_known_records"], "records", "Known numeric F/EF magnitude"),
        ("mag_unknown_records", catalog["mag_unknown_records"], "records", "mag=-9 or unknown"),
        ("significant_mag_ge3_records", catalog["significant_records"], "records", "Derived mag>=3 threshold; sg is not used"),
        ("violent_mag_ge4_records", catalog["violent_records"], "records", "Derived mag>=4 threshold"),
        ("mag5_records", catalog["mag5_records"], "records", "Derived mag=5 threshold"),
        ("fatalities_sum", catalog["fatalities_sum"], "people", "Sum of source records; not an independent census"),
        ("injuries_sum", catalog["injuries_sum"], "people", "Sum of source records; not an independent census"),
        ("coordinate_valid_records", catalog["coordinate_valid_records"], "records", "Basic numeric/range QC only"),
        ("duration_valid_records", catalog["duration_valid_records"], "records", "Records with usable end date/time"),
    ]
    for indicator, value, units, caveat in aggregate:
        add(catalog_event, "catalog_aggregate", indicator, value, units, source=catalog_source,
            scope="SPC actual single tracks, 1950–2025", caveat=caveat)
    yearly = read_csv("tornado_summary_by_year.csv")
    loss_sum = sum(float(row["loss_usd_sum_screening_only"] or 0) for row in yearly)
    loss_coverage = sum(int(row["loss_usd_coverage_rows"]) for row in yearly)
    add(catalog_event, "catalog_aggregate", "loss_usd_sum_screening_only", loss_sum, "USD",
        source=catalog_source, scope="schema-aware screening interpretation only",
        caveat="Not an official inflation-adjusted damage total; pre-1996 categories excluded and zero loss is not necessarily $0")
    add(catalog_event, "catalog_aggregate", "loss_usd_coverage_records", loss_coverage, "records",
        source=catalog_source, scope="schema-aware screening interpretation only",
        caveat="Coverage count for the screening loss sum")

    # One row per selected case and per event indicator.  The wide catalog is
    # the complete source; this long table is convenient for plotting/joining.
    cases = read_csv("tornado_case_overviews.csv")
    case_fields = [
        ("om", "spc_om", "identifier"), ("mag_numeric", "mag_numeric", "F/EF rating"),
        ("fatalities", "fatalities", "people"), ("injuries", "injuries", "people"),
        ("total_casualties", "total_casualties", "people"),
        ("length_km", "path_length", "km"), ("width_m", "maximum_damage_width", "m"),
        ("loss_usd_interpreted", "loss_usd_screening", "USD"),
        ("endpoint_distance_km", "endpoint_distance", "km"),
        ("duration_minutes", "duration", "minutes"),
        ("coordinate_valid_flag", "coordinate_valid", "flag"),
    ]
    for case in cases:
        event_key = f"SPC:{case['source_file']}:{case['source_row_number']}:{case['om']}"
        for field, indicator, units in case_fields:
            value = case.get(field, "")
            if value == "":
                continue
            caveat = "Source record; see tornado_indicator_dictionary.csv and source-specific QC"
            if field == "loss_usd_interpreted":
                caveat = "Screening-only unit interpretation; not an official current-dollar damage total"
            elif field in ("length_km", "width_m", "endpoint_distance_km"):
                caveat = "Damage-path geometry, not a direct radar track or circulation measurement"
            elif field in ("fatalities", "injuries", "total_casualties"):
                caveat = "Reported impact statistic, not a physical wind observable"
            add(event_key, "case_event_indicator", indicator, value, units,
                source=case["source_url"], scope="SPC actual single-track source row",
                caveat=caveat, case_name=case.get("case_name", ""))

    # Detailed Moore reconciliation values.
    reconciliation = read_json("moore_event_reconciliation.json")
    checks = reconciliation["checks"]
    moore_source = "https://www.weather.gov/oun/events-20130520"
    for key in [
        "spc_length_miles", "length_sum_miles", "spc_injuries", "injury_sum",
        "spc_fatalities", "death_sum", "spc_property_loss_million_usd",
        "ncei_property_damage_usd", "linked_fatality_rows",
    ]:
        add("MOORE_2013", "event_reconciliation", key, checks[key],
            "see source field", source=moore_source, scope="whole track and two county segments",
            caveat="Reconciled event-impact record; not a direct wind measurement")
    for key in ["length_matches", "injuries_match", "fatalities_match", "coordinate_continuity", "property_loss_matches"]:
        add("MOORE_2013", "event_qc", key, int(checks[key]), "boolean",
            source=moore_source, scope="SPC/NCEI reconciliation", caveat="Internal consistency check, not physical validation")

    # Bounded NCEI cross-check aggregates.  Segment-level values remain in the
    # separate ncei_tornado_segments.csv table; these aggregates are not a claim
    # that county segments are independent tornadoes.
    ncei_path = CURATED / "ncei_reconciliation_summary.json"
    if ncei_path.exists():
        ncei = read_json("ncei_reconciliation_summary.json")
        ncei_base = "https://www.ncei.noaa.gov/pub/data/swdi/stormevents/csvfiles/"
        ncei_aggregates = [
            ("ncei_tornado_segments", ncei["ncei_tornado_segments"], "segment_rows"),
            ("ncei_location_rows", ncei["ncei_location_rows"], "location_rows"),
            ("ncei_fatality_summary_rows", ncei["ncei_fatality_summary_rows"], "event_segments_with_aggregate_fatality_rows"),
            ("spc_candidate_pairs", ncei["spc_candidate_pairs"], "candidate_pairs"),
        ]
        for indicator, value, units in ncei_aggregates:
            add("NCEI:CROSSCHECK", "ncei_aggregate", indicator, value, units,
                source=ncei_base, scope="nine SPC cross-check years only",
                caveat="NCEI county/zone segments and candidate links; not independent whole-track tornado totals")
        for status, value in ncei["match_status_counts"].items():
            add("NCEI:CROSSCHECK", "ncei_reconciliation_qc", status, value, "segment_rows",
                source=ncei_base, scope="bounded candidate reconciliation",
                caveat="Candidate status is diagnostic, not proof of event identity")
        for year_row in ncei["by_year"]:
            year = year_row["year"]
            source_name = Path(year_row.get("source_details", "")).name
            source = ncei_base + source_name if source_name else ncei_base
            for indicator in [
                "ncei_tornado_segments", "ncei_unique_event_ids", "ncei_location_rows",
                "ncei_fatality_rows_linked", "spc_actual_rows_year", "match_unique_strong_candidate",
                "match_ambiguous_multiple_strong_candidates", "match_provisional_candidate",
                "match_no_candidate_within_thresholds",
            ]:
                value = year_row.get(indicator, 0)
                if isinstance(value, (int, float)):
                    add(f"NCEI:{year}", "ncei_year_aggregate", indicator, value, "rows",
                        source=source, scope=f"NCEI {year} cross-check; SPC {year} actual rows kept separate",
                        caveat="Segment counts and candidate counts are not independent tornado counts or physical validation")

    # Every reported sounding index, with explicit units and source time.
    sounding_units = {
        "showalter_index_c": "°C", "virtual_lifted_index_c": "°C", "sweat_index": "index",
        "k_index_c": "°C", "cross_totals_c": "°C", "vertical_totals_c": "°C", "total_totals_c": "°C",
        "downdraft_cape_j_kg": "J/kg", "most_unstable_cape_j_kg": "J/kg", "most_unstable_cin_j_kg": "J/kg",
        "lcl_pressure_hpa": "hPa", "lcl_height_m": "m", "precipitable_water_mm": "mm",
        "bulk_wind_difference_0_6km_agl_m_s": "m/s",
    }
    for sounding in read_csv("moore_sounding_indices.csv"):
        for indicator, units in sounding_units.items():
            value = sounding.get(indicator, "")
            if value == "":
                continue
            category = "derived_environmental_indicator" if indicator.startswith("bulk_wind") else "environmental_observation"
            caveat = "Observed/derived environmental context; not a complete tornado-scale initial/boundary condition"
            if indicator.startswith("bulk_wind"):
                caveat += "; linear interpolation of observed wind vectors; not official SPC STP/SCP"
            add("MOORE_2013", category, indicator, value, units, sounding["observation_utc"],
                sounding["source_url"], f"Wyoming station {sounding['station_id']}", caveat)

    # Radar metadata and every available field statistic for the two low sweeps.
    radar = read_json("ktlx_20130520_201643_summary.json")
    radar_source = radar["source_url"]
    radar_scope = "KTLX NEXRAD Level II volume 20130520_201643; selected sweeps 0 and 1"
    add("MOORE_2013", "radar_metadata", "volume_start_utc", radar["volume_start_utc"], "ISO time", radar["volume_start_utc"], radar_source, radar_scope, "Volume metadata")
    add("MOORE_2013", "radar_metadata", "volume_end_utc", radar["volume_end_utc"], "ISO time", radar["volume_end_utc"], radar_source, radar_scope, "Volume metadata")
    for key, units in [("latitude", "degrees"), ("longitude", "degrees"), ("altitude_m", "m")]:
        add("MOORE_2013", "radar_metadata", f"radar_{key}", radar["radar"][key], units, radar["volume_start_utc"], radar_source, radar_scope, "Radar location metadata")
    for sweep in radar["sweeps"]:
        index = sweep["sweep_index"]
        prefix = f"sweep{index}"
        add("MOORE_2013", "radar_metadata", f"{prefix}_target_fixed_angle", sweep["target_fixed_angle_deg"], "degrees", radar["volume_start_utc"], radar_source, radar_scope, "Split-cut sweep metadata")
        add("MOORE_2013", "radar_metadata", f"{prefix}_mean_elevation", sweep["mean_elevation_deg"], "degrees", radar["volume_start_utc"], radar_source, radar_scope, "Split-cut sweep metadata")
        add("MOORE_2013", "radar_metadata", f"{prefix}_ray_count", sweep["ray_count"], "rays", radar["volume_start_utc"], radar_source, radar_scope, "Selected sweep ray count")
        for stat, value in sweep["nyquist_velocity_m_s"].items():
            if value is not None:
                add("MOORE_2013", "radar_metadata", f"{prefix}_nyquist_{stat}", value, "m/s", radar["volume_start_utc"], radar_source, radar_scope, "Nyquist metadata; not a measured tornado wind")
        for field, stats in sweep["fields"].items():
            units = stats.get("units", "")
            for stat in ["valid_gates", "min", "max", "mean", "p99"]:
                value = stats.get(stat)
                if value is not None:
                    add("MOORE_2013", "radar_observation", f"{prefix}_{field}_{stat}", value, units if stat != "valid_gates" else "gates", radar["volume_start_utc"], radar_source, radar_scope + "; selected range gates", "Radar moment at finite range/pulse volume/beam height; radial velocity is not tangential wind")
        for screening, value in sweep["screening_counts_in_sample_range"].items():
            add("MOORE_2013", "radar_screening", f"{prefix}_{screening}", value, "gates", radar["volume_start_utc"], radar_source, radar_scope + "; selected range gates", "Screening candidate only; not a confirmed debris signature")

    # Reduced-lab outputs remain a separate category and are never labelled as
    # empirical tornado observations.
    for row in read_csv("model_diagnostics.csv"):
        add("REDUCED_LAB", "model_output", f"{row['run_id']}:{row['metric']}", row["value"], row["units"],
            source="../tornado-lab/solver.py", scope=row["scope"],
            caveat="Reduced periodic dimensionless solver diagnostic; not a real-tornado forecast or empirical validation",
            physical_comparable="false")
    for row in read_csv("descriptive_comparison.csv"):
        add("REDUCED_LAB_VS_MOORE", "descriptive_comparison_not_validation", row["comparison"],
            "see empirical_value/model_value", row["empirical_units"] + " vs " + row["model_units"],
            source="data/curated/descriptive_comparison.csv", scope="descriptive side-by-side only",
            caveat=row["reason"], empirical_value=row["empirical_value"], model_value=row["model_value"],
            physical_comparable="false")

    fields = ["indicator_id", "event_key", "case_name", "category", "indicator", "value", "units", "time_utc", "source", "scope", "caveat", "empirical_value", "model_value", "physical_comparable"]
    write_csv(CURATED / "indicator_library.csv", rows, fields)
    # Separate review tables make the category boundaries explicit even to a
    # user who never opens the long library.
    review_groups = {
        "event_indicators.csv": {"case_event_indicator", "catalog_aggregate", "event_reconciliation", "event_qc", "ncei_aggregate", "ncei_year_aggregate", "ncei_reconciliation_qc"},
        "environmental_indicators.csv": {"environmental_observation", "derived_environmental_indicator"},
        "radar_indicators.csv": {"radar_metadata", "radar_observation", "radar_screening"},
        "model_indicators.csv": {"model_output", "descriptive_comparison_not_validation"},
    }
    for filename, categories in review_groups.items():
        write_csv(CURATED / filename, [row for row in rows if row["category"] in categories], fields)

    coverage = [
        {"event_key": catalog_event, "category": "event_damage", "status": "available", "coverage": f"{catalog['actual_rows']} actual single-track rows", "source": catalog_source, "limitations": "Damage records; F/EF is not direct wind; segment scope and loss units require QC"},
        {"event_key": "CATALOG:SPC_RAW_SEGMENTS", "category": "segment_geometry", "status": "available", "coverage": f"{catalog['raw_segment_rows']} raw rows", "source": "https://www.spc.noaa.gov/wcm/data/1950-2025_all_tornadoes.csv", "limitations": "Includes state/county segments; do not count rows as independent tornadoes"},
        {"event_key": "NCEI:CROSSCHECK", "category": "event_segments", "status": "available_bounded_nine_years", "coverage": "1999, 2005–2008, 2011, 2013, 2016, 2020; details/locations/fatalities", "source": "https://www.ncei.noaa.gov/pub/data/swdi/stormevents/csvfiles/", "limitations": "County/zone segments are not independent tornadoes; candidate SPC links are not a universal crosswalk"},
        {"event_key": "NCEI:OTHER_YEARS", "category": "event_segments", "status": "not_acquired", "coverage": "NCEI years outside the nine cross-check years", "source": "https://www.ncei.noaa.gov/pub/data/swdi/stormevents/csvfiles/", "limitations": "No values inferred; this is not a complete 1950–2025 NCEI reconciliation"},
        {"event_key": "MOORE_2013", "category": "event_reconciliation", "status": "available", "coverage": "SPC whole track + NCEI McClain/Cleveland segments", "source": "https://www.weather.gov/oun/events-20130520", "limitations": "Source-specific time labels and fatality-date QC remain"},
        {"event_key": "MOORE_2013", "category": "soundings", "status": "available", "coverage": "2 Wyoming profiles at 12 and 18 UTC", "source": "https://weather.uwyo.edu/wsgi/sounding?datetime=2013-05-20%2018%3A00%3A00&id=72357&type=TEXT%3ALIST", "limitations": "Environmental context only; not a complete 3D initial/boundary condition"},
        {"event_key": "MOORE_2013", "category": "radar", "status": "available", "coverage": "KTLX volume 20130520_201643; sweeps 0 and 1", "source": radar_source, "limitations": "Radial moments at finite range/pulse volume/beam height; split-cut moments differ"},
        {"event_key": "CATALOG:OTHER_EVENTS", "category": "soundings", "status": "not_acquired", "coverage": "No additional event-specific profiles in this phase", "source": "https://weather.uwyo.edu/", "limitations": "Blank/not acquired; values are not inferred"},
        {"event_key": "CATALOG:OTHER_EVENTS", "category": "radar", "status": "not_acquired", "coverage": "No additional event-specific NEXRAD volumes in this phase", "source": "https://registry.opendata.aws/noaa-nexrad/", "limitations": "Blank/not acquired; values are not inferred"},
        {"event_key": "CATALOG:ALL", "category": "reanalysis", "status": "not_downloaded_account_and_terms_required", "coverage": "ERA5 lead only", "source": "https://cds.climate.copernicus.eu/datasets/reanalysis-era5-single-levels?tab=overview", "limitations": "Account/terms and environmental-context limitations apply"},
        {"event_key": "REDUCED_LAB", "category": "model_output", "status": "available_descriptive_only", "coverage": "Control/gyre reduced spectral diagnostics", "source": "../tornado-lab/solver.py", "limitations": "Periodic dimensionless solver; no physical mapping"},
        {"event_key": "REDUCED_LAB_VS_CATALOG", "category": "physical_validation", "status": "not_possible_with_current_mapping", "coverage": "No validated empirical error metric", "source": "data/curated/comparison_manifest.json", "limitations": "Requires coordinate, radar/damage forward operators, environmental boundary conditions and full-scale physically scaled solver"},
    ]
    write_csv(CURATED / "indicator_coverage.csv", coverage, ["event_key", "category", "status", "coverage", "source", "limitations"])
    category_counts = Counter(row["category"] for row in rows)
    summary = {
        "indicator_rows": len(rows), "selected_case_rows": len(cases),
        "category_counts": dict(sorted(category_counts.items())),
        "physical_comparable_false_rows": sum(row["physical_comparable"] == "false" for row in rows),
        "coverage_rows": len(coverage),
        "notice": "Long-form library combines empirical event indicators, Moore environmental/radar observations, and separate reduced-model diagnostics. It is not a common physical validation target.",
        "files": {"library": "data/curated/indicator_library.csv", "coverage": "data/curated/indicator_coverage.csv", "reviews": list(review_groups)},
    }
    write_json(CURATED / "indicator_library_summary.json", summary)
    readme = f"""# Empirical tornado indicator library

The file `data/curated/indicator_library.csv` contains **{len(rows)}** long-form indicator records:

- {len(cases)} selected SPC cases and their event indicators;
- aggregate indicators for the whole 1950–2025 catalog;
- separate NCEI segment/year aggregates for the nine cross-check years;
- detailed Moore reconciliation, soundings, and radar moments;
- separate reduced-model diagnostics and a descriptive comparison.

Categories are not mixed: `case_event_indicator`, `catalog_aggregate`, `ncei_aggregate`, `ncei_year_aggregate`, `ncei_reconciliation_qc`, `event_reconciliation`, `environmental_observation`, `radar_observation`, `radar_metadata`, `radar_screening`, `model_output`, and `descriptive_comparison_not_validation`.

`physical_comparable=false` means the numeric values must not be used as a common tornado-wind target. See `data/curated/indicator_coverage.csv` for the explicit list of missing sources and `data/curated/tornado_indicator_dictionary.csv` for wide-catalog definitions.

Main files:

- `data/curated/tornado_catalog.csv.gz` — wide catalog with 73,458 records;
- `data/curated/tornado_segment_catalog.csv.gz` — raw segment dump;
- `data/curated/tornado_case_overviews.csv` — 50 selected cases;
- `data/curated/indicator_library.csv` — long indicator library;
- `data/curated/indicator_coverage.csv` — data availability/absence;
- `data/curated/ncei_tornado_segments.csv` and `ncei_spc_candidates.csv` — separate NCEI segment/candidate reviews;
- `CATALOG_REPORT.md`, `CASE_OVERVIEWS.md`, and `NCEI_RECONCILIATION.md` — review documents.
"""
    (ROOT / "INDICATORS.md").write_text(readme, encoding="utf-8")
    review_lines = [
        "# Individual indicator reviews", "",
        "These tables are views of the shared `indicator_library.csv`; they do not create a common physical wind target.", "",
        "| Table | Categories | Records |", "|---|---|---:|",
    ]
    for filename, categories in review_groups.items():
        count = sum(row["category"] in categories for row in rows)
        review_lines.append(f"| `data/curated/{filename}` | {', '.join(sorted(categories))} | {count} |")
    review_lines += [
        "", "Environmental observations are context, not complete tornado-scale initial/boundary conditions. Radar moments are radial observables at finite range/pulse volume/beam height, not EF damage ratings or tangential winds. Model outputs remain descriptive-only and `physical_comparable=false`.", "",
        "Missing environmental/radar fields for other events are marked in `data/curated/indicator_coverage.csv`; no values are inferred.", "",
    ]
    (ROOT / "INDICATOR_REVIEWS.md").write_text("\n".join(review_lines), encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
