#!/usr/bin/env python3
"""Build a multi-event empirical tornado catalog and descriptive overviews.

The SPC files have different scopes and, in the full dump, different record
schemas.  This script keeps those distinctions visible.  It does not infer
radar winds, EF winds, or a physical model target from the catalog.
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import io
import json
import math
import os
import re
import statistics
from collections import Counter, defaultdict
from datetime import datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
CURATED = ROOT / "data" / "curated"
FIGURES = ROOT / "figures"
SPC_BASE = "https://www.spc.noaa.gov/wcm/data/"
ACTUAL_NAME = "1950-2025_actual_tornadoes.csv"
ALL_NAME = "1950-2025_all_tornadoes.csv"
ACTUAL_PATH = RAW / ACTUAL_NAME
ALL_PATH = RAW / ALL_NAME

ORIGINAL_FIELDS = [
    "om", "yr", "mo", "dy", "date", "time", "tz", "st", "stf", "stn",
    "mag", "inj", "fat", "loss", "closs", "slat", "slon", "elat", "elon",
    "len", "wid", "ns", "sn", "sg", "f1", "f2", "f3", "f4", "fc", "edat", "etime",
]

STATE_NAMES = {
    "AL": "Alabama", "AK": "Alaska", "AZ": "Arizona", "AR": "Arkansas",
    "CA": "California", "CO": "Colorado", "CT": "Connecticut", "DE": "Delaware",
    "FL": "Florida", "GA": "Georgia", "HI": "Hawaii", "ID": "Idaho",
    "IL": "Illinois", "IN": "Indiana", "IA": "Iowa", "KS": "Kansas",
    "KY": "Kentucky", "LA": "Louisiana", "ME": "Maine", "MD": "Maryland",
    "MA": "Massachusetts", "MI": "Michigan", "MN": "Minnesota", "MS": "Mississippi",
    "MO": "Missouri", "MT": "Montana", "NE": "Nebraska", "NV": "Nevada",
    "NH": "New Hampshire", "NJ": "New Jersey", "NM": "New Mexico", "NY": "New York",
    "NC": "North Carolina", "ND": "North Dakota", "OH": "Ohio", "OK": "Oklahoma",
    "OR": "Oregon", "PA": "Pennsylvania", "RI": "Rhode Island", "SC": "South Carolina",
    "SD": "South Dakota", "TN": "Tennessee", "TX": "Texas", "UT": "Utah",
    "VT": "Vermont", "VA": "Virginia", "WA": "Washington", "WV": "West Virginia",
    "WI": "Wisconsin", "WY": "Wyoming", "DC": "District of Columbia",
    "PR": "Puerto Rico", "VI": "Virgin Islands",
}

SEGMENT_ROLES = {
    (1, 1, 1): "entire_track_or_state_summary",
    (1, 0, -9): "continuing_county_fips",
    (2, 0, 1): "two_state_whole_track_summary",
    (2, 1, 2): "state_segment",
    (2, 0, -9): "continuing_county_for_two_state",
    (3, 0, 1): "three_state_whole_track_summary",
    (3, 1, 2): "state_segment",
    (3, 0, -9): "continuing_county_for_three_state",
}

# Names are context labels only.  Values always come from the identified SPC
# row; official pages can contain revised values and are not substituted.
CASE_MATCHES = [
    {
        "name": "Bridge Creek–Moore/OKC (1999)",
        "date": "1999-05-03", "time": "17:26:00", "st": "OK", "mag": "5",
        "context_url": "https://w2.weather.gov/oun/events-19990503-may3faqs",
        "note": "NWS FAQ context; SPC row values retained.",
    },
    {
        "name": "Greensburg (2007; SPC full-dump row)",
        "date": "2007-05-04", "time": "20:03:00", "st": "KS", "mag": "5",
        "context_url": "https://www.weather.gov/media/ict/whfiles/wh0504.txt",
        "note": "NWS context may use revised time/length; see case_source_comparisons.csv.",
    },
    {
        "name": "Tuscaloosa–Birmingham (2011)",
        "date": "2011-04-27", "time": "15:43:00", "st": "AL", "mag": "4",
        "context_url": "https://www.weather.gov/bmx/event_04272011",
        "note": "NWS outbreak context; casualty revisions are not silently merged.",
    },
    {
        "name": "Joplin (2011)",
        "date": "2011-05-22", "time": "16:34:00", "st": "MO", "mag": "5",
        "context_url": "https://www.weather.gov/media/publications/assessments/Joplin_tornado.pdf",
        "note": "NWS assessment context; SPC row values retained.",
    },
    {
        "name": "Newcastle–Moore (2013)",
        "date": "2013-05-20", "time": "13:56:00", "st": "OK", "mag": "5",
        "context_url": "https://www.weather.gov/oun/events-20130520",
        "note": "Detailed Moore reconciliation is in REPORT.md.",
    },
    {
        "name": "El Reno (2013)",
        "date": "2013-05-31", "time": "17:03:00", "st": "OK", "mag": "3",
        "context_url": "https://w2.weather.gov/oun/events-20130531-elreno",
        "note": "NWS FAQ context; EF3 damage rating is not a radar wind measurement.",
    },
]

ANNUAL_FILES = [
    "90-99_torn.csv", "2005-2007_torn.csv", "2008_torn.csv",
    "2011_torn.csv", "spc_2013_torn.csv", "2016_torn.csv", "2020_torn.csv",
]

DERIVED_FIELDS = [
    "source_row_number", "source_file", "source_url", "source_schema", "record_scope",
    "year", "month", "day", "decade", "decade_label", "state_name", "rating_scale",
    "mag_numeric", "mag_unknown_flag", "rating_estimated_flag", "rating_original_unknown_flag",
    "significant_mag_ge3_flag", "violent_mag_ge4_flag", "mag5_flag",
    "injuries", "fatalities", "total_casualties", "impact_category",
    "loss_raw_numeric", "loss_category_code", "loss_unit_interpretation", "loss_unit_qc",
    "loss_usd_interpreted", "loss_usd_log10", "positive_loss_value_flag",
    "length_miles", "length_km", "length_valid_flag", "width_yards", "width_m", "width_valid_flag",
    "damage_width_to_path_length_ratio", "start_latitude", "start_longitude",
    "end_latitude", "end_longitude", "coordinate_valid_flag", "coordinate_qc",
    "endpoint_distance_km", "endpoint_distance_to_reported_length_ratio",
    "duration_minutes", "duration_qc", "source_hour", "day_of_year", "season",
    "source_night_flag", "utc_offset_hours_interpreted", "time_zone_qc",
    "county_fips_present_count", "county_fips_all_zero_flag", "segment_role",
    "om_occurrences_in_source", "om_unique_in_source_flag", "event_match_key",
]


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def read_csv(path: Path) -> list[dict]:
    with path.open(newline="", encoding="utf-8-sig", errors="replace") as f:
        return list(csv.DictReader(f))


def write_csv(path: Path, rows: list[dict], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: "" if row.get(key) is None else row.get(key, "") for key in fields})


def write_csv_gz(path: Path, rows: list[dict], fields: list[str]) -> None:
    """Write a deterministic gzip-compressed CSV without a second large copy."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("wb") as raw:
        with gzip.GzipFile(fileobj=raw, mode="wb", compresslevel=6, mtime=0) as compressed:
            with io.TextIOWrapper(compressed, encoding="utf-8", newline="") as text:
                writer = csv.DictWriter(text, fieldnames=fields, extrasaction="ignore")
                writer.writeheader()
                for row in rows:
                    writer.writerow({key: "" if row.get(key) is None else row.get(key, "") for key in fields})


def write_json(path: Path, value) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")


def number(value: object) -> float | None:
    try:
        if value is None or str(value).strip() == "":
            return None
        result = float(value)
        return result if math.isfinite(result) else None
    except (TypeError, ValueError):
        return None


def integer(value: object) -> int | None:
    result = number(value)
    return int(result) if result is not None and result.is_integer() else None


def parse_date(value: str):
    try:
        return datetime.strptime(value, "%Y-%m-%d")
    except (TypeError, ValueError):
        return None


def parse_clock(value: str):
    if not re.fullmatch(r"\d{2}:\d{2}:\d{2}", value or ""):
        return None
    try:
        return datetime.strptime(value, "%H:%M:%S")
    except ValueError:
        return None


def haversine_km(lat1: float, lon1: float, lat2: float, lon2: float) -> float:
    radius = 6371.0088
    p1, p2 = math.radians(lat1), math.radians(lat2)
    dp = math.radians(lat2 - lat1)
    dl = math.radians(lon2 - lon1)
    a = math.sin(dp / 2) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl / 2) ** 2
    return 2 * radius * math.asin(min(1.0, math.sqrt(a)))


def source_url_for(name: str) -> str:
    if name == "spc_2013_torn.csv":
        return SPC_BASE + "2013_torn.csv"
    return SPC_BASE + name


def loss_information(row: dict, source_name: str) -> dict:
    """Return raw loss, unit interpretation, and a screening-only USD value.

    The SPC specification explicitly defines pre-1996 loss as categories and
    1996+ loss as millions of dollars.  The downloaded full dump has an
    extended edat/etime schema from 2007 onward with whole-dollar-looking
    values.  That interpretation is labelled inferred, not presented as an
    official cross-year damage total.
    """
    year = integer(row.get("yr"))
    raw = number(row.get("loss"))
    extended = bool((row.get("edat") or "").strip() or (row.get("etime") or "").strip())
    if source_name in (ACTUAL_NAME, ALL_NAME):
        if year is not None and year < 1996:
            return {
                "loss_category_code": integer(raw), "loss_unit_interpretation": "pre_1996_category_code",
                "loss_unit_qc": "SPC specification: category code, not a dollar amount",
                "loss_usd_interpreted": None,
            }
        if extended and year is not None and year >= 2007:
            return {
                "loss_category_code": None, "loss_unit_interpretation": "whole_usd_extended_schema_inferred",
                "loss_unit_qc": "Full-dump extended schema; whole-dollar interpretation inferred from downloaded values; verify before official aggregation",
                "loss_usd_interpreted": raw,
            }
        if year is not None and 1996 <= year <= 2006 and not extended:
            return {
                "loss_category_code": None, "loss_unit_interpretation": "million_usd_legacy",
                "loss_unit_qc": "Legacy SPC million-USD field; zero does not necessarily mean $0",
                "loss_usd_interpreted": raw * 1e6 if raw is not None else None,
            }
        return {
            "loss_category_code": None, "loss_unit_interpretation": "unresolved_schema",
            "loss_unit_qc": "No reliable unit interpretation; USD value left blank",
            "loss_usd_interpreted": None,
        }
    # Annual/decade files use the million-USD convention before 2016;
    # the SPC change log says whole dollars begin with the 2016 data.
    if year is not None and year < 1996:
        return {"loss_category_code": integer(raw), "loss_unit_interpretation": "pre_1996_category_code", "loss_unit_qc": "Category code, not dollars", "loss_usd_interpreted": None}
    if year is not None and year < 2016:
        return {"loss_category_code": None, "loss_unit_interpretation": "million_usd_legacy", "loss_unit_qc": "Annual/decade file legacy million-USD field; zero does not necessarily mean $0", "loss_usd_interpreted": raw * 1e6 if raw is not None else None}
    return {"loss_category_code": None, "loss_unit_interpretation": "whole_usd_annual_2016_plus", "loss_unit_qc": "SPC change log: whole dollars beginning with 2016 data", "loss_usd_interpreted": raw}


def segment_role(row: dict) -> str:
    key = (integer(row.get("ns")), integer(row.get("sn")), integer(row.get("sg")))
    return SEGMENT_ROLES.get(key, "other_or_unknown_segment_flags")


def derive_row(row: dict, source_name: str, row_number: int, scope: str, om_counts: Counter) -> dict:
    out = {key: row.get(key, "") for key in ORIGINAL_FIELDS}
    year = integer(row.get("yr"))
    month = integer(row.get("mo"))
    day = integer(row.get("dy"))
    date = parse_date(row.get("date", ""))
    clock = parse_clock(row.get("time", ""))
    mag = number(row.get("mag"))
    mag_valid = mag is not None and 0 <= mag <= 5
    injuries = number(row.get("inj"))
    fatalities = number(row.get("fat"))
    injuries = injuries if injuries is not None and injuries >= 0 else None
    fatalities = fatalities if fatalities is not None and fatalities >= 0 else None
    length = number(row.get("len"))
    width = number(row.get("wid"))
    length_valid = length is not None and length > 0
    width_valid = width is not None and width > 0
    slat, slon = number(row.get("slat")), number(row.get("slon"))
    elat, elon = number(row.get("elat")), number(row.get("elon"))
    coords = (slat, slon, elat, elon)
    coordinate_valid = all(v is not None for v in coords) and -90 <= slat <= 90 and -90 <= elat <= 90 and -180 <= slon <= 180 and -180 <= elon <= 180 and not (slat == 0 and slon == 0 and elat == 0 and elon == 0)
    endpoint_distance = haversine_km(slat, slon, elat, elon) if coordinate_valid else None
    length_km = length * 1.609344 if length_valid else None
    width_m = width * 0.9144 if width_valid else None
    loss = loss_information(row, source_name)
    extended = bool((row.get("edat") or "").strip() or (row.get("etime") or "").strip())
    duration = None
    duration_qc = "end date/time not available"
    if (row.get("edat") or "").strip() and (row.get("etime") or "").strip():
        start = datetime.combine(date.date(), clock.time()) if date and clock else None
        end_date = parse_date(row.get("edat", ""))
        end_clock = parse_clock(row.get("etime", ""))
        end = datetime.combine(end_date.date(), end_clock.time()) if end_date and end_clock else None
        if start and end:
            seconds = (end - start).total_seconds()
            if seconds >= 0:
                duration = seconds / 60
                duration_qc = "derived from source local clocks; same timezone convention"
            else:
                duration_qc = "end precedes start; duration left blank"
        else:
            duration_qc = "invalid end date/time"
    if date:
        day_of_year = date.timetuple().tm_yday
    else:
        day_of_year = None
    if month in (12, 1, 2):
        season = "DJF"
    elif month in (3, 4, 5):
        season = "MAM"
    elif month in (6, 7, 8):
        season = "JJA"
    elif month in (9, 10, 11):
        season = "SON"
    else:
        season = None
    tz = row.get("tz", "")
    if tz == "3":
        utc_offset = -6
        timezone_qc = "SPC legacy specification: tz=3=CST; fixed offset"
    elif tz == "9":
        utc_offset = 0
        timezone_qc = "SPC specification: tz=9=GMT"
    else:
        utc_offset = None
        timezone_qc = "timezone code not interpreted; see source schema/QC"
    fc = integer(row.get("fc"))
    ns, sn, sg = integer(row.get("ns")), integer(row.get("sn")), integer(row.get("sg"))
    fips = [integer(row.get(f"f{i}")) or 0 for i in range(1, 5)]
    om = row.get("om", "")
    om_year_key = (row.get("yr", ""), om)
    out.update({
        "source_row_number": row_number, "source_file": f"data/raw/{source_name}",
        "source_url": source_url_for(source_name), "source_schema": "extended_edat_etime" if extended else "legacy_no_edat",
        "record_scope": scope, "year": year, "month": month, "day": day,
        "decade": (year // 10) * 10 if year is not None else None,
        "decade_label": f"{(year // 10) * 10}s" if year is not None else None,
        "state_name": STATE_NAMES.get(row.get("st", ""), row.get("st", "")),
        "rating_scale": "F" if year is not None and year < 2007 else ("F/EF transition" if year == 2007 else "EF"),
        "mag_numeric": mag if mag_valid else None, "mag_unknown_flag": int(not mag_valid),
        "rating_estimated_flag": int(fc == 1), "rating_original_unknown_flag": int(fc == 1),
        "significant_mag_ge3_flag": int(mag_valid and mag >= 3),
        "violent_mag_ge4_flag": int(mag_valid and mag >= 4), "mag5_flag": int(mag_valid and mag == 5),
        "injuries": injuries, "fatalities": fatalities,
        "total_casualties": injuries + fatalities if injuries is not None and fatalities is not None else None,
        "impact_category": "unknown" if injuries is None or fatalities is None else ("fatalities_reported" if fatalities > 0 else ("injuries_reported_no_fatalities" if injuries > 0 else "no_casualties_reported")),
        "loss_raw_numeric": number(row.get("loss")), **loss,
        "loss_usd_log10": math.log10(loss["loss_usd_interpreted"]) if loss["loss_usd_interpreted"] is not None and loss["loss_usd_interpreted"] > 0 else None,
        "positive_loss_value_flag": int(number(row.get("loss")) is not None and number(row.get("loss")) > 0),
        "length_miles": length if length_valid else None, "length_km": length_km,
        "length_valid_flag": int(length_valid), "width_yards": width if width_valid else None,
        "width_m": width_m, "width_valid_flag": int(width_valid),
        "damage_width_to_path_length_ratio": width_m / (length_km * 1000) if length_km and width_m else None,
        "start_latitude": slat, "start_longitude": slon, "end_latitude": elat, "end_longitude": elon,
        "coordinate_valid_flag": int(coordinate_valid),
        "coordinate_qc": "valid" if coordinate_valid else "missing_zero_or_out_of_range",
        "endpoint_distance_km": endpoint_distance,
        "endpoint_distance_to_reported_length_ratio": endpoint_distance / length_km if endpoint_distance is not None and length_km else None,
        "duration_minutes": duration, "duration_qc": duration_qc,
        "source_hour": clock.hour if clock else None, "day_of_year": day_of_year, "season": season,
        "source_night_flag": int(clock.hour < 6 or clock.hour >= 18) if clock else None,
        "utc_offset_hours_interpreted": utc_offset, "time_zone_qc": timezone_qc,
        "county_fips_present_count": sum(value != 0 for value in fips),
        "county_fips_all_zero_flag": int(all(value == 0 for value in fips)),
        "segment_role": segment_role(row),
        "om_occurrences_in_source": om_counts[om_year_key], "om_unique_in_source_flag": int(om_counts[om_year_key] == 1),
        "event_match_key": "|".join([row.get("date", ""), row.get("time", ""), row.get("st", ""), row.get("mag", "")]),
    })
    return out


def load_derived(path: Path, scope: str) -> list[dict]:
    rows = read_csv(path)
    # om is a count within a year, not a globally unique identifier.  Count
    # repetitions within (year, om), rather than across all decades.
    om_counts = Counter((row.get("yr", ""), row.get("om", "")) for row in rows)
    return [derive_row(row, path.name, i + 2, scope, om_counts) for i, row in enumerate(rows)]


def finite_values(rows: list[dict], key: str) -> list[float]:
    return [float(row[key]) for row in rows if isinstance(row.get(key), (int, float)) and math.isfinite(float(row[key]))]


def summarize(rows: list[dict], key_function) -> list[dict]:
    groups: dict[object, list[dict]] = defaultdict(list)
    for row in rows:
        groups[key_function(row)].append(row)
    result = []
    for key in sorted(groups, key=lambda x: str(x)):
        group = groups[key]
        losses = finite_values(group, "loss_usd_interpreted")
        lengths = finite_values(group, "length_km")
        widths = finite_values(group, "width_m")
        result.append({
            "group": key, "record_count": len(group),
            "mag_known_count": sum(row["mag_unknown_flag"] == 0 for row in group),
            "mag_unknown_count": sum(row["mag_unknown_flag"] == 1 for row in group),
            "significant_mag_ge3_count": sum(row["significant_mag_ge3_flag"] for row in group),
            "violent_mag_ge4_count": sum(row["violent_mag_ge4_flag"] for row in group),
            "mag5_count": sum(row["mag5_flag"] for row in group),
            "fatalities_sum": sum(row["fatalities"] or 0 for row in group),
            "injuries_sum": sum(row["injuries"] or 0 for row in group),
            "total_casualties_sum": sum(row["total_casualties"] or 0 for row in group),
            "positive_loss_value_rows": sum(row["positive_loss_value_flag"] for row in group),
            "loss_usd_coverage_rows": len(losses),
            "loss_usd_sum_screening_only": sum(losses),
            "length_valid_rows": len(lengths), "length_km_sum": sum(lengths),
            "length_km_median": statistics.median(lengths) if lengths else None,
            "width_valid_rows": len(widths), "width_m_median": statistics.median(widths) if widths else None,
            "coordinate_valid_rows": sum(row["coordinate_valid_flag"] for row in group),
            "duration_valid_rows": sum(row["duration_minutes"] is not None for row in group),
        })
    return result


def select_cases(rows: list[dict]) -> list[dict]:
    selected: dict[str, dict] = {}

    def add(row: dict, reason: str, match: dict | None = None) -> None:
        key = row["source_file"] + "|" + row["source_row_number"].__str__()
        if key not in selected:
            selected[key] = dict(row)
            selected[key]["selection_reasons"] = reason
            selected[key]["case_name"] = match["name"] if match else ""
            selected[key]["context_url"] = match["context_url"] if match else ""
            selected[key]["context_note"] = match["note"] if match else ""
        else:
            selected[key]["selection_reasons"] += ";" + reason

    for match in CASE_MATCHES:
        candidates = [row for row in rows if (row["date"], row["time"], row["st"], row["mag"]) == (match["date"], match["time"], match["st"], match["mag"])]
        if len(candidates) != 1:
            raise RuntimeError(f"expected one SPC row for {match['name']}, found {len(candidates)}")
        add(candidates[0], "named_context_case", match)
    for field, label, count in [
        ("fatalities", "top_fatalities", 12), ("injuries", "top_injuries", 12),
        ("loss_usd_interpreted", "top_screening_loss", 12),
        ("length_km", "top_path_length", 12), ("width_m", "top_width", 12),
    ]:
        candidates = [row for row in rows if isinstance(row.get(field), (int, float)) and math.isfinite(float(row[field]))]
        candidates.sort(key=lambda row: float(row[field]), reverse=True)
        for row in candidates[:count]:
            add(row, label)
    # Include a compact set of high-rated events even when their impacts are zero.
    for row in sorted([r for r in rows if r["mag5_flag"]], key=lambda r: (r["fatalities"] or 0, r["injuries"] or 0), reverse=True)[:12]:
        add(row, "mag5_case")
    return sorted(selected.values(), key=lambda row: (row["date"], row["time"], row["source_file"], row["source_row_number"]))


def case_comparisons() -> list[dict]:
    """Compare named SPC rows with the corresponding annual/decade rows.

    Only exact-time matches are kept when they exist.  If a revised source has
    a different clock time (for example Greensburg), only the nearest candidate
    within two hours is retained.  Other tornadoes on the same day are excluded.
    """
    full_rows = read_csv(ACTUAL_PATH)
    annual_rows = []
    for name in ANNUAL_FILES:
        path = RAW / name
        if path.exists():
            for row_number, row in enumerate(read_csv(path), start=2):
                annual_rows.append((name, row, row_number))
    output = []
    for match in CASE_MATCHES:
        full = [row for row in full_rows if (row["date"], row["time"], row["st"], row["mag"]) == (match["date"], match["time"], match["st"], match["mag"])]
        if len(full) != 1:
            continue

        def make_entry(name: str, row: dict, row_number: int, basis: str, distance: float | None = None) -> dict:
            info = loss_information(row, name)
            return {
                "case_name": match["name"], "context_url": match["context_url"],
                "source_file": f"data/raw/{name}", "source_url": source_url_for(name),
                "source_row_number": row_number, "match_basis": basis,
                "time_distance_minutes": distance,
                **{key: row.get(key, "") for key in ORIGINAL_FIELDS},
                "loss_unit_interpretation": info["loss_unit_interpretation"],
                "loss_usd_interpreted": info["loss_usd_interpreted"],
                "loss_unit_qc": info["loss_unit_qc"],
                "comparison_note": "Source-specific row; values are not merged or treated as a universal crosswalk.",
            }

        row = full[0]
        output.append(make_entry(ACTUAL_NAME, row, full_rows.index(row) + 2, "exact_full_dump_match", 0.0))
        for name in ANNUAL_FILES:
            candidates = [(row, number) for source_name, row, number in annual_rows if source_name == name and row["date"] == match["date"] and row["st"] == match["st"] and row["mag"] == match["mag"]]
            if not candidates:
                continue
            def distance(item) -> float:
                try:
                    a = datetime.strptime(item[0]["time"], "%H:%M:%S")
                    b = datetime.strptime(match["time"], "%H:%M:%S")
                    return abs((a - b).total_seconds()) / 60
                except ValueError:
                    return 1e9
            exact = [item for item in candidates if item[0]["time"] == match["time"]]
            if exact:
                for candidate, number in exact:
                    output.append(make_entry(name, candidate, number, "exact_time_same_date_state_rating", 0.0))
            else:
                nearest = min(candidates, key=lambda item: (distance(item), -int(item[0]["fat"] or 0), -int(item[0]["inj"] or 0)))
                if distance(nearest) <= 120:
                    output.append(make_entry(name, nearest[0], nearest[1], "nearest_time_within_120_minutes", distance(nearest)))
    return output


def indicator_dictionary() -> list[dict]:
    definitions = [
        ("mag_numeric", "Numeric F/EF magnitude when 0–5; -9 and invalid values are blank", "rating", "SPC mag; scale changes around 2007"),
        ("rating_scale", "F before 2007, transition label in 2007, EF afterward", "category", "SPC specification; not a wind measurement"),
        ("significant_mag_ge3_flag", "1 when known magnitude is at least 3", "derived flag", "Derived threshold; sg is not used as a significance flag"),
        ("violent_mag_ge4_flag", "1 when known magnitude is at least 4", "derived flag", "Derived threshold"),
        ("mag5_flag", "1 when known magnitude is exactly 5", "derived flag", "Derived threshold"),
        ("total_casualties", "Injuries plus fatalities", "people", "Reported impact count; not a physical observable"),
        ("loss_usd_interpreted", "Screening-only USD interpretation using source schema", "USD", "Pre-1996 categories and zero-loss caveats; not an official inflation-adjusted total"),
        ("loss_usd_log10", "Base-10 logarithm of positive interpreted loss", "log10 USD", "Blank for zero, missing, pre-1996 categories, or unresolved units"),
        ("length_km", "Reported path length converted from miles", "km", "Damage-path length, not a radar track"),
        ("width_m", "Reported maximum damage-path width converted from yards", "m", "Not funnel diameter or circulation radius"),
        ("damage_width_to_path_length_ratio", "Width in metres divided by path length in metres", "dimensionless", "Damage-geometry ratio only"),
        ("endpoint_distance_km", "Haversine distance between source start/end coordinates", "km", "Not necessarily the reported damage-path length"),
        ("endpoint_distance_to_reported_length_ratio", "Endpoint distance divided by reported path length", "dimensionless", "Geometry QC indicator, not a track-fidelity score"),
        ("duration_minutes", "End minus start using source local clocks", "minutes", "Blank when end fields are absent or invalid"),
        ("segment_role", "Role decoded from ns/sn/sg flags", "category", "Prevents treating continuing county/state segments as independent tornadoes"),
        ("om_occurrences_in_source", "Number of rows with the same (year, om) in the source file", "rows", "om is source-specific and not a universal NCEI EVENT_ID"),
        ("event_match_key", "Date|time|state|magnitude matching key", "text", "Only a matching aid; not guaranteed unique"),
        ("source_night_flag", "1 for source-clock hour <06 or >=18", "flag", "Source-clock based; not a universal local-night classification"),
        ("coordinate_valid_flag", "1 when coordinates are numeric, in range, and not all zero", "flag", "Does not validate survey accuracy"),
        ("loss_unit_interpretation", "Schema-specific loss unit label", "category", "Read together with loss_unit_qc"),
    ]
    return [{"indicator": name, "definition": definition, "units_or_type": unit, "caveat": caveat} for name, definition, unit, caveat in definitions]


def make_figure(actual: list[dict], cases: list[dict]) -> None:
    os.environ.setdefault("MPLCONFIGDIR", "/tmp/tornado-empirical-mpl")
    Path(os.environ["MPLCONFIGDIR"]).mkdir(parents=True, exist_ok=True)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    fig, axes = plt.subplots(2, 2, figsize=(15, 10))
    fig.suptitle("SPC empirical tornado catalog (1950–2025): records and damage indicators", fontsize=15)
    # Rating counts, keeping unknown separate.
    labels = ["unknown", "0", "1", "2", "3", "4", "5"]
    counts = [sum(row["mag_unknown_flag"] for row in actual)] + [sum(row["mag_numeric"] == float(i) for row in actual) for i in range(6)]
    axes[0, 0].bar(labels, counts, color="#477ea8")
    axes[0, 0].set_title("Magnitude / rating counts")
    axes[0, 0].set_ylabel("single-track records")
    axes[0, 0].tick_params(axis="x", rotation=35)
    # Annual counts.
    years = sorted({row["year"] for row in actual if row["year"] is not None})
    annual = [sum(row["year"] == year for row in actual) for year in years]
    axes[0, 1].plot(years, annual, color="#7a5195", linewidth=1.2)
    axes[0, 1].set_title("Records by source year")
    axes[0, 1].set_xlabel("year")
    axes[0, 1].set_ylabel("records")
    # Log-log damage geometry for significant events.
    significant = [row for row in actual if row["significant_mag_ge3_flag"] and row["length_km"] and row["width_m"]]
    if significant:
        x = [row["length_km"] for row in significant]
        y = [row["width_m"] for row in significant]
        axes[1, 0].scatter(x, y, s=8, alpha=0.25, color="#2a9d8f")
        axes[1, 0].set_xscale("log")
        axes[1, 0].set_yscale("log")
    axes[1, 0].set_title("Damage path length vs maximum width (mag ≥3)")
    axes[1, 0].set_xlabel("reported length (km, log scale)")
    axes[1, 0].set_ylabel("reported width (m, log scale)")
    # Top fatalities among selected cases.
    top = sorted([row for row in cases if row.get("fatalities") is not None], key=lambda row: row["fatalities"], reverse=True)[:10]
    labels = [f"{row['date']} {row['st']} F/EF{row['mag']}" for row in top][::-1]
    values = [row["fatalities"] for row in top][::-1]
    axes[1, 1].barh(labels, values, color="#c44e52")
    axes[1, 1].set_title("Selected cases with most reported fatalities")
    axes[1, 1].set_xlabel("fatalities (source records)")
    axes[1, 1].tick_params(axis="y", labelsize=7)
    fig.text(0.01, 0.01, "Descriptive SPC records only. EF/F ratings are damage-based; loss units and segment scopes require QC.", fontsize=9, color="#555555")
    fig.tight_layout(rect=(0, 0.035, 1, 0.96))
    FIGURES.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGURES / "tornado_catalog_overview.png", dpi=160)
    plt.close(fig)


def md_value(key: str, value) -> str:
    if value is None or value == "":
        return "—"
    if isinstance(value, float):
        if not math.isfinite(value):
            return "—"
        if abs(value) >= 1e6:
            return f"{value:,.0f}"
        if value.is_integer():
            return str(int(value))
        return f"{value:.3f}".rstrip("0").rstrip(".")
    return str(value)


def md_table(rows: list[dict], columns: list[tuple[str, str]], limit: int | None = None) -> str:
    if limit is not None:
        rows = rows[:limit]
    lines = ["| " + " | ".join(title for _, title in columns) + " |", "|" + "|".join(["---"] * len(columns)) + "|"]
    for row in rows:
        lines.append("| " + " | ".join(md_value(key, row.get(key)) for key, _ in columns) + " |")
    return "\n".join(lines)


def make_reports(actual: list[dict], cases: list[dict], summary: dict) -> None:
    top_fatal = sorted([r for r in actual if r["fatalities"] is not None], key=lambda r: r["fatalities"], reverse=True)[:10]
    top_inj = sorted([r for r in actual if r["injuries"] is not None], key=lambda r: r["injuries"], reverse=True)[:10]
    top_len = sorted([r for r in actual if r["length_km"] is not None], key=lambda r: r["length_km"], reverse=True)[:10]
    named = [r for r in cases if r.get("case_name")]
    columns = [("date", "Date"), ("time", "Time"), ("st", "State"), ("mag", "F/EF"), ("fatalities", "Fatalities"), ("injuries", "Injuries"), ("length_km", "Path, km"), ("width_m", "Width, m")]
    named_columns = [("case_name", "Case"), ("date", "Date"), ("st", "State"), ("mag_numeric", "F/EF"), ("fatalities", "Fatalities"), ("injuries", "Injuries"), ("length_km", "Path, km"), ("width_m", "Width, m"), ("loss_usd_interpreted", "Damage*, USD")]
    report = f"""# Extended overview of empirical tornadoes (SPC 1950–2025)

## Scope and coverage

The catalog includes **{len(actual):,}** single tracks from SPC `actual_tornadoes.csv` for 1950–2025. The raw dump `all_tornadoes.csv` is kept separately with **{summary['raw_segment_rows']:,}** rows, including state segments and continuing county codes. Segments are not counted as new tornadoes.

Sources: [SPC WCM](https://www.spc.noaa.gov/wcm/) and the [database format description](https://www.spc.noaa.gov/wcm/data/SPC_severe_database_description.pdf). The records are Damage/Storm Data records, not direct wind measurements.

## Headline indicators

- Known numeric rating: {summary['mag_known_records']:,}; unknown (`mag=-9`): {summary['mag_unknown_records']:,}.
- `mag >= 3`: {summary['significant_records']:,}; `mag >= 4`: {summary['violent_records']:,}; `mag = 5`: {summary['mag5_records']:,}.
- Sums over catalog records: fatalities {summary['fatalities_sum']:,.0f}, injuries {summary['injuries_sum']:,.0f}. These are sums of source records, not an independent census of people.
- Valid coordinates: {summary['coordinate_valid_records']:,}; records with duration: {summary['duration_valid_records']:,}.
- Loss values are not merged blindly: before 1996, `loss` is a categorical code; in the SPC format used from 1996 onward it is millions of dollars; in the extended full-dump schema the whole-dollar interpretation is flagged as inferred. Zero does not necessarily mean `$0`.

## Ten records with the most fatalities

{md_table(top_fatal, columns)}

## Ten records with the most injuries

{md_table(top_inj, columns)}

## Ten longest paths

{md_table(top_len, columns)}

## Named context cases

The values below come from the cited full-dump SPC row. Official pages may carry revised values; they are not merged automatically.

{md_table(named, named_columns)}

`*` Damage is a screening-only interpretation of units, not an official aggregated estimate in current dollars. Detailed alternative source records: `data/curated/case_source_comparisons.csv`.

## Indicator set

The wide table `data/curated/tornado_catalog.csv.gz` contains the original 31 fields plus derived indicators: rating and its uncertainty, fatalities/injuries/total casualties, path in miles and km, width in yards and meters, the width-to-path-length ratio, coordinates and the haversine distance, duration, season, source-clock hour, county FIPS, segment role, `om` repetition, coordinate/time/unit QC, and the `mag>=3`, `mag>=4`, `mag=5` flags. The raw segment dump is kept in `data/curated/tornado_segment_catalog.csv.gz`.

Additionally generated: summaries by year, decade, state, month, and rating; the long indicator library file (event indicators, NCEI aggregates, Moore soundings/radar, and separate model diagnostics); the data-availability matrix; the indicator dictionary; and the figure `figures/tornado_catalog_overview.png`.

## Limitations

1. The F/EF rating is a damage-based estimate, not a direct wind measurement.
2. `ns/sn/sg` describe segments; `sg` is not a significant-tornado flag.
3. `om` is source-specific and unique only within a year; it is not a universal NCEI `EVENT_ID`.
4. Endpoint coordinates do not replace the detailed damage track.
5. Soundings/radar for other cases were not acquired; their absence is explicitly marked in `indicator_coverage.csv`.
6. Model diagnostics are not physically comparable to this catalog without a forward mapping.
7. The NCEI reconciliation is bounded to the nine cross-check years; other years are not downloaded and are not claimed as reconciled.

Reproduce: `python scripts/build_tornado_catalog.py`, `python scripts/build_ncei_reconciliation.py`, then `python scripts/build_indicator_library.py`.
"""
    ncei_path = CURATED / "ncei_reconciliation_summary.json"
    if ncei_path.exists():
        ncei = json.loads(ncei_path.read_text(encoding="utf-8"))
        ncei_section = f"""## NCEI cross-check (bounded, not a complete archive)

A separate NCEI–SPC review covers nine years: 1999, 2005–2008, 2011, 2013, 2016, and 2020. `data/curated/ncei_tornado_segments.csv` contains **{ncei['ncei_tornado_segments']:,}** NCEI tornado segment rows; the location and aggregate fatality tables are stored separately. The candidate links in `ncei_spc_candidates.csv` are not a universal crosswalk and do not modify source values.

"""
        report = report.replace("## Limitations", ncei_section + "## Limitations", 1)
    (ROOT / "CATALOG_REPORT.md").write_text(report, encoding="utf-8")
    case_report = """# Individual empirical tornado case overviews

Each case below cites a specific SPC row. The F/EF rating, fatalities, injuries, path, and width values are source records; official context pages do not replace them.

"""
    for row in named:
        duration_text = f"{row['duration_minutes']:.1f} min" if row["duration_minutes"] is not None else "not available"
        case_report += f"""## {row['case_name']}

- SPC: `{row['source_file']}`, row {row['source_row_number']}, `om={row['om']}`.
- Date/time (source clock): {row['date']} {row['time']} (`tz={row['tz']}`).
- Rating: {row['rating_scale']} {row['mag']}; fatalities {md_value('fatalities', row['fatalities'])}, injuries {md_value('injuries', row['injuries'])}.
- Path: {row['length_miles']} mi / {row['length_km']:.3f} km; maximum width: {row['width_yards']} yd / {row['width_m']:.1f} m.
- Coordinates: ({row['start_latitude']}, {row['start_longitude']}) → ({row['end_latitude']}, {row['end_longitude']}); endpoint distance {row['endpoint_distance_km']:.3f} km.
- Duration: {duration_text}.
- Damage: raw `{row['loss']}`, interpretation `{row['loss_unit_interpretation']}`, screening USD `{row['loss_usd_interpreted']}`.
- Context: {row['context_url']} — {row['context_note']}

"""
    case_report += "\nThe full set of selected cases and inclusion reasons: `data/curated/tornado_case_overviews.csv`.\n"
    (ROOT / "CASE_OVERVIEWS.md").write_text(case_report, encoding="utf-8")


def main() -> None:
    CURATED.mkdir(parents=True, exist_ok=True)
    if not ACTUAL_PATH.exists() or not ALL_PATH.exists():
        raise FileNotFoundError("download the two SPC full-dump CSV files first")
    actual = load_derived(ACTUAL_PATH, "SPC_actual_single_tracks_source_declared")
    raw_segments = load_derived(ALL_PATH, "SPC_raw_database_dump_includes_segments")
    fields = ORIGINAL_FIELDS + DERIVED_FIELDS
    write_csv_gz(CURATED / "tornado_catalog.csv.gz", actual, fields)
    write_csv_gz(CURATED / "tornado_segment_catalog.csv.gz", raw_segments, fields)
    # Remove superseded uncompressed CSV outputs if present.
    for superseded_name in ("tornado_catalog.csv", "tornado_segment_catalog.csv"):
        superseded = CURATED / superseded_name
        if superseded.exists():
            superseded.unlink()
    cases = select_cases(actual)
    case_fields = fields + ["selection_reasons", "case_name", "context_url", "context_note"]
    write_csv(CURATED / "tornado_case_overviews.csv", cases, case_fields)
    comparisons = case_comparisons()
    comparison_fields = ["case_name", "context_url", "source_file", "source_url", "source_row_number", "match_basis", "time_distance_minutes"] + ORIGINAL_FIELDS + ["loss_unit_interpretation", "loss_usd_interpreted", "loss_unit_qc", "comparison_note"]
    write_csv(CURATED / "case_source_comparisons.csv", comparisons, comparison_fields)

    summaries = {
        "by_year": summarize(actual, lambda r: r["year"]),
        "by_decade": summarize(actual, lambda r: r["decade_label"]),
        "by_state": summarize(actual, lambda r: r["st"]),
        "by_month": summarize(actual, lambda r: r["month"]),
        "by_rating": summarize(actual, lambda r: (r["rating_scale"], r["mag"] if r["mag_unknown_flag"] == 0 else "unknown")),
    }
    for name, rows in summaries.items():
        write_csv(CURATED / f"tornado_summary_{name}.csv", rows, list(rows[0]))
    write_csv(CURATED / "tornado_indicator_dictionary.csv", indicator_dictionary(), ["indicator", "definition", "units_or_type", "caveat"])

    mag_counts = Counter(row["mag"] for row in actual)
    schema_counts = Counter(row["source_schema"] for row in actual)
    loss_counts = Counter(row["loss_unit_interpretation"] for row in actual)
    segment_counts = Counter(row["segment_role"] for row in raw_segments)
    summary = {
        "catalog_scope": "SPC actual_tornadoes.csv single tracks, source-declared; raw segment dump kept separately",
        "actual_rows": len(actual), "raw_segment_rows": len(raw_segments),
        "year_min": min(row["year"] for row in actual if row["year"] is not None),
        "year_max": max(row["year"] for row in actual if row["year"] is not None),
        "mag_counts_raw": dict(sorted(mag_counts.items())),
        "mag_known_records": sum(row["mag_unknown_flag"] == 0 for row in actual),
        "mag_unknown_records": sum(row["mag_unknown_flag"] == 1 for row in actual),
        "significant_records": sum(row["significant_mag_ge3_flag"] for row in actual),
        "violent_records": sum(row["violent_mag_ge4_flag"] for row in actual),
        "mag5_records": sum(row["mag5_flag"] for row in actual),
        "fatalities_sum": sum(row["fatalities"] or 0 for row in actual),
        "injuries_sum": sum(row["injuries"] or 0 for row in actual),
        "coordinate_valid_records": sum(row["coordinate_valid_flag"] for row in actual),
        "duration_valid_records": sum(row["duration_minutes"] is not None for row in actual),
        "schema_counts": dict(schema_counts), "loss_unit_counts": dict(loss_counts),
        "raw_segment_role_counts": dict(segment_counts),
        "om_duplicate_rows_actual": sum(row["om_occurrences_in_source"] > 1 for row in actual),
        "source_files": [
            {"path": f"data/raw/{name}", "sha256": sha256(RAW / name), "url": source_url_for(name)}
            for name in (ACTUAL_NAME, ALL_NAME)
        ],
        "selected_case_count": len(cases),
        "limitations": [
            "F/EF ratings are damage-based, not direct wind measurements.",
            "ns/sn/sg describe track/county/state segments; sg is not a significance flag.",
            "om is source-specific and not a universal NCEI EVENT_ID crosswalk.",
            "Loss units and pre-1996 categories require schema-aware interpretation; zero loss is not necessarily $0.",
            "Environmental and radar observations are available only for the separately curated Moore sample.",
            "Model diagnostics are not physically comparable to this catalog without a forward mapping.",
            "NCEI reconciliation is bounded to nine cross-check years; other NCEI years are not claimed as reconciled.",
        ],
    }
    write_json(CURATED / "tornado_catalog_summary.json", summary)
    make_figure(actual, cases)
    make_reports(actual, cases, summary)
    print(json.dumps({"actual_rows": len(actual), "raw_segment_rows": len(raw_segments), "selected_cases": len(cases), "source_comparison_rows": len(comparisons), "outputs": str(CURATED)}, indent=2))


if __name__ == "__main__":
    main()
