#!/usr/bin/env python3
"""Build a bounded NCEI tornado-segment table and conservative SPC candidates.

NCEI EVENT_ID rows are county/zone segments, not automatically separate
 tornadoes.  SPC actual rows are whole tracks.  Candidate links are diagnostic
only: they never overwrite either source's values or become a universal crosswalk.
"""
from __future__ import annotations

import csv
import gzip
import json
import math
import re
from collections import Counter, defaultdict
from datetime import datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
CURATED = ROOT / "data" / "curated"
YEARS = ["1999", "2005", "2006", "2007", "2008", "2011", "2013", "2016", "2020"]
BASE = "https://www.ncei.noaa.gov/pub/data/swdi/stormevents/csvfiles/"
SPC_PATH = RAW / "1950-2025_actual_tornadoes.csv"

STATE_TO_ABBR = {
    "ALABAMA": "AL", "ALASKA": "AK", "ARIZONA": "AZ", "ARKANSAS": "AR", "CALIFORNIA": "CA",
    "COLORADO": "CO", "CONNECTICUT": "CT", "DELAWARE": "DE", "DISTRICT OF COLUMBIA": "DC",
    "FLORIDA": "FL", "GEORGIA": "GA", "HAWAII": "HI", "IDAHO": "ID", "ILLINOIS": "IL",
    "INDIANA": "IN", "IOWA": "IA", "KANSAS": "KS", "KENTUCKY": "KY", "LOUISIANA": "LA",
    "MAINE": "ME", "MARYLAND": "MD", "MASSACHUSETTS": "MA", "MICHIGAN": "MI", "MINNESOTA": "MN",
    "MISSISSIPPI": "MS", "MISSOURI": "MO", "MONTANA": "MT", "NEBRASKA": "NE", "NEVADA": "NV",
    "NEW HAMPSHIRE": "NH", "NEW JERSEY": "NJ", "NEW MEXICO": "NM", "NEW YORK": "NY",
    "NORTH CAROLINA": "NC", "NORTH DAKOTA": "ND", "OHIO": "OH", "OKLAHOMA": "OK", "OREGON": "OR",
    "PENNSYLVANIA": "PA", "RHODE ISLAND": "RI", "SOUTH CAROLINA": "SC", "SOUTH DAKOTA": "SD",
    "TENNESSEE": "TN", "TEXAS": "TX", "UTAH": "UT", "VERMONT": "VT", "VIRGINIA": "VA",
    "WASHINGTON": "WA", "WEST VIRGINIA": "WV", "WISCONSIN": "WI", "WYOMING": "WY",
    "PUERTO RICO": "PR", "VIRGIN ISLANDS": "VI", "GUAM": "GU", "AMERICAN SAMOA": "AS",
    "NORTHERN MARIANA ISLANDS": "MP",
}

DETAIL_FIELDS = [
    "source_file", "source_url", "source_sha256", "source_row_number", "year", "event_id", "episode_id",
    "state", "state_fips", "county_type", "county_fips", "county_name", "wfo", "begin_yearmonth",
    "begin_day", "begin_time", "end_yearmonth", "end_day", "end_time", "begin_date_time", "cz_timezone",
    "end_date_time", "injuries_direct", "injuries_indirect", "deaths_direct", "deaths_indirect",
    "damage_property", "damage_crops", "source", "tor_f_scale", "tor_length", "tor_width",
    "tor_other_wfo", "tor_other_cz_state", "tor_other_cz_fips", "tor_other_cz_name", "begin_range",
    "begin_azimuth", "begin_location", "end_range", "end_azimuth", "end_location", "begin_lat", "begin_lon",
    "end_lat", "end_lon", "data_source", "event_key", "date", "state_abbr", "rating_scale", "mag_numeric",
    "rating_unknown_flag", "injuries_total", "fatalities_total", "length_miles", "length_km", "width_yards",
    "width_m", "damage_property_usd_screening", "damage_property_unit_qc", "begin_latitude", "begin_longitude",
    "end_latitude", "end_longitude", "coordinate_valid_flag", "endpoint_distance_km", "begin_time_normalized",
    "spc_candidate_count", "spc_match_status", "spc_candidate_event_key", "spc_match_scope",
    "best_time_difference_minutes", "best_coordinate_distance_km", "location_row_count", "fatality_row_count",
    "fatality_date_counts", "fatality_type_counts", "narrative_present_flag",
]


def digest(path: Path) -> str:
    import hashlib
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def write_csv(path: Path, rows: list[dict], fields: list[str]) -> None:
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: "" if row.get(key) is None else row.get(key, "") for key in fields})


def write_json(path: Path, value) -> None:
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")


def num(value) -> float | None:
    if value is None or str(value).strip() == "":
        return None
    try:
        result = float(str(value).strip())
        return result if math.isfinite(result) else None
    except (ValueError, TypeError):
        return None


def integer(value) -> float | None:
    result = num(value)
    return result


def damage_usd(value) -> tuple[float | None, str]:
    if value is None or str(value).strip() == "":
        return None, "blank_source_value"
    text = str(value).strip().upper().replace(",", "")
    match = re.fullmatch(r"([0-9]+(?:\.[0-9]+)?)([KMB]?)", text)
    if not match:
        return None, "unparsed_source_value"
    multiplier = {"": 1, "K": 1_000, "M": 1_000_000, "B": 1_000_000_000}[match.group(2)]
    return float(match.group(1)) * multiplier, "NCEI suffix interpreted as K/M/B; screening only"


def haversine(lat1, lon1, lat2, lon2) -> float | None:
    values = [num(x) for x in (lat1, lon1, lat2, lon2)]
    if any(x is None for x in values):
        return None
    lat1, lon1, lat2, lon2 = values
    if not (-90 <= lat1 <= 90 and -90 <= lat2 <= 90 and -180 <= lon1 <= 180 and -180 <= lon2 <= 180):
        return None
    p1, p2 = math.radians(lat1), math.radians(lat2)
    dp, dl = math.radians(lat2 - lat1), math.radians(lon2 - lon1)
    a = math.sin(dp / 2) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl / 2) ** 2
    return 6371.0088 * 2 * math.asin(min(1.0, math.sqrt(a)))


def parse_date(row: dict) -> str:
    ym = str(row.get("BEGIN_YEARMONTH", "")).strip()
    day = str(row.get("BEGIN_DAY", "")).strip()
    try:
        if re.fullmatch(r"\d{6}", ym) and day.isdigit():
            return datetime(int(ym[:4]), int(ym[4:]), int(day)).strftime("%Y-%m-%d")
        if str(row.get("YEAR", "")).isdigit() and row.get("MONTH_NAME"):
            return datetime.strptime(f"{row['YEAR']} {row['MONTH_NAME']} {day}", "%Y %B %d").strftime("%Y-%m-%d")
    except ValueError:
        pass
    return ""


def parse_time(value) -> str:
    text = str(value or "").strip()
    if re.fullmatch(r"\d{4}", text):
        return f"{text[:2]}:{text[2:]}:00"
    if re.fullmatch(r"\d{1,2}:\d{2}(?::\d{2})?", text):
        parts = [int(x) for x in text.split(":")]
        while len(parts) < 3:
            parts.append(0)
        return f"{parts[0]:02d}:{parts[1]:02d}:{parts[2]:02d}"
    return ""


def time_minutes(date: str, time: str) -> float | None:
    if not date or not time:
        return None
    try:
        return (datetime.strptime(date + " " + time, "%Y-%m-%d %H:%M:%S") - datetime(1970, 1, 1)).total_seconds() / 60
    except ValueError:
        return None


def source_records() -> dict[tuple[str, str], dict]:
    path = RAW / "ncei_catalog_acquisition.json"
    if not path.exists():
        return {}
    data = json.loads(path.read_text(encoding="utf-8"))
    return {(row.get("year"), row.get("kind")): row for row in data.get("downloads", [])}


def source_path(year: str, kind: str, records: dict) -> tuple[Path | None, dict]:
    record = records.get((year, kind))
    if not record or record.get("status") == "failed":
        return None, record or {}
    path = ROOT / record["path"]
    return (path if path.exists() else None), record


def read_details(year: str, path: Path, record: dict) -> list[dict]:
    output = []
    with gzip.open(path, "rt", encoding="utf-8-sig", errors="replace", newline="") as f:
        reader = csv.DictReader(f)
        for row_number, raw in enumerate(reader, start=2):
            if str(raw.get("EVENT_TYPE") or "").strip().lower() != "tornado":
                continue
            rating = str(raw.get("TOR_F_SCALE", "") or "").strip().upper()
            rating_match = re.fullmatch(r"(F|EF)([0-5])", rating)
            mag = rating_match.group(2) if rating_match else ("-9" if rating in ("", "UNKNOWN", "-9") else "")
            begin_lat, begin_lon = num(raw.get("BEGIN_LAT")), num(raw.get("BEGIN_LON"))
            end_lat, end_lon = num(raw.get("END_LAT")), num(raw.get("END_LON"))
            coordinate_valid = int(all(x is not None for x in (begin_lat, begin_lon, end_lat, end_lon)))
            damage, damage_qc = damage_usd(raw.get("DAMAGE_PROPERTY"))
            length = num(raw.get("TOR_LENGTH"))
            width = num(raw.get("TOR_WIDTH"))
            injuries_direct, injuries_indirect = integer(raw.get("INJURIES_DIRECT")), integer(raw.get("INJURIES_INDIRECT"))
            deaths_direct, deaths_indirect = integer(raw.get("DEATHS_DIRECT")), integer(raw.get("DEATHS_INDIRECT"))
            injuries_total = None if injuries_direct is None and injuries_indirect is None else (injuries_direct or 0) + (injuries_indirect or 0)
            fatalities_total = None if deaths_direct is None and deaths_indirect is None else (deaths_direct or 0) + (deaths_indirect or 0)
            date = parse_date(raw)
            state = str(raw.get("STATE", "") or "").strip().upper()
            event_id = str(raw.get("EVENT_ID", "") or "").strip()
            out = {
                "source_file": record.get("path", ""), "source_url": record.get("url", BASE),
                "source_sha256": record.get("sha256", ""), "source_row_number": row_number,
                "year": year, "event_id": event_id, "episode_id": raw.get("EPISODE_ID", ""),
                "state": raw.get("STATE", ""), "state_fips": raw.get("STATE_FIPS", ""),
                "county_type": raw.get("CZ_TYPE", ""), "county_fips": raw.get("CZ_FIPS", ""),
                "county_name": raw.get("CZ_NAME", ""), "wfo": raw.get("WFO", ""),
                "begin_yearmonth": raw.get("BEGIN_YEARMONTH", ""), "begin_day": raw.get("BEGIN_DAY", ""),
                "begin_time": raw.get("BEGIN_TIME", ""), "end_yearmonth": raw.get("END_YEARMONTH", ""),
                "end_day": raw.get("END_DAY", ""), "end_time": raw.get("END_TIME", ""),
                "begin_date_time": raw.get("BEGIN_DATE_TIME", ""), "cz_timezone": raw.get("CZ_TIMEZONE", ""),
                "end_date_time": raw.get("END_DATE_TIME", ""), "injuries_direct": raw.get("INJURIES_DIRECT", ""),
                "injuries_indirect": raw.get("INJURIES_INDIRECT", ""), "deaths_direct": raw.get("DEATHS_DIRECT", ""),
                "deaths_indirect": raw.get("DEATHS_INDIRECT", ""), "damage_property": raw.get("DAMAGE_PROPERTY", ""),
                "damage_crops": raw.get("DAMAGE_CROPS", ""), "source": raw.get("SOURCE", ""),
                "tor_f_scale": rating, "tor_length": raw.get("TOR_LENGTH", ""), "tor_width": raw.get("TOR_WIDTH", ""),
                "tor_other_wfo": raw.get("TOR_OTHER_WFO", ""), "tor_other_cz_state": raw.get("TOR_OTHER_CZ_STATE", ""),
                "tor_other_cz_fips": raw.get("TOR_OTHER_CZ_FIPS", ""), "tor_other_cz_name": raw.get("TOR_OTHER_CZ_NAME", ""),
                "begin_range": raw.get("BEGIN_RANGE", ""), "begin_azimuth": raw.get("BEGIN_AZIMUTH", ""),
                "begin_location": raw.get("BEGIN_LOCATION", ""), "end_range": raw.get("END_RANGE", ""),
                "end_azimuth": raw.get("END_AZIMUTH", ""), "end_location": raw.get("END_LOCATION", ""),
                "begin_lat": raw.get("BEGIN_LAT", ""), "begin_lon": raw.get("BEGIN_LON", ""),
                "end_lat": raw.get("END_LAT", ""), "end_lon": raw.get("END_LON", ""),
                "data_source": raw.get("DATA_SOURCE", ""), "event_key": f"NCEI:{year}:{event_id}",
                "date": date, "state_abbr": STATE_TO_ABBR.get(state, ""), "rating_scale": rating_match.group(1) if rating_match else "unknown",
                "mag_numeric": mag, "rating_unknown_flag": int(not rating_match),
                "injuries_total": injuries_total, "fatalities_total": fatalities_total,
                "length_miles": length, "length_km": length * 1.609344 if length is not None else None,
                "width_yards": width, "width_m": width * 0.9144 if width is not None else None,
                "damage_property_usd_screening": damage, "damage_property_unit_qc": damage_qc,
                "begin_latitude": begin_lat, "begin_longitude": begin_lon, "end_latitude": end_lat, "end_longitude": end_lon,
                "coordinate_valid_flag": coordinate_valid,
                "endpoint_distance_km": haversine(begin_lat, begin_lon, end_lat, end_lon),
                "begin_time_normalized": parse_time(raw.get("BEGIN_TIME")),
                "spc_candidate_count": 0, "spc_match_status": "not_assessed", "spc_candidate_event_key": "",
                "spc_match_scope": "whole_track_candidate_not_segment_identity", "best_time_difference_minutes": "",
                "best_coordinate_distance_km": "", "location_row_count": 0, "fatality_row_count": 0,
                "fatality_date_counts": "", "fatality_type_counts": "",
                "narrative_present_flag": int(bool((raw.get("EVENT_NARRATIVE") or "").strip())),
            }
            output.append(out)
    return output


def read_locations(year: str, path: Path | None, record: dict, event_ids: set[str]) -> tuple[list[dict], int]:
    if path is None:
        return [], 0
    output = []
    unmatched = 0
    with gzip.open(path, "rt", encoding="utf-8-sig", errors="replace", newline="") as f:
        reader = csv.DictReader(f)
        for row_number, raw in enumerate(reader, start=2):
            event_id = str(raw.get("EVENT_ID", "") or "").strip()
            if event_id not in event_ids:
                unmatched += 1
                continue
            output.append({
                "source_file": record.get("path", ""), "source_url": record.get("url", BASE),
                "source_sha256": record.get("sha256", ""), "source_row_number": row_number,
                "year": year, "event_key": f"NCEI:{year}:{event_id}", "event_id": event_id,
                "episode_id": raw.get("EPISODE_ID", ""), "location_index": raw.get("LOCATION_INDEX", ""),
                "range": raw.get("RANGE", ""), "azimuth": raw.get("AZIMUTH", ""), "location": raw.get("LOCATION", ""),
                "latitude": raw.get("LATITUDE", ""), "longitude": raw.get("LONGITUDE", ""),
                "latitude2": raw.get("LAT2", ""), "longitude2": raw.get("LON2", ""),
            })
    return output, unmatched


def read_fatalities(year: str, path: Path | None, record: dict, event_ids: set[str]) -> tuple[dict[str, dict], int]:
    if path is None:
        return {}, 0
    grouped: dict[str, dict] = {}
    unmatched = 0
    with gzip.open(path, "rt", encoding="utf-8-sig", errors="replace", newline="") as f:
        reader = csv.DictReader(f)
        for raw in reader:
            event_id = str(raw.get("EVENT_ID", "") or "").strip()
            if event_id not in event_ids:
                unmatched += 1
                continue
            item = grouped.setdefault(event_id, {"dates": Counter(), "types": Counter(), "count": 0})
            item["count"] += 1
            item["dates"][raw.get("FATALITY_DATE", "") or "blank"] += 1
            item["types"][raw.get("FATALITY_TYPE", "") or "blank"] += 1
    return grouped, unmatched


def load_spc() -> list[dict]:
    output = []
    with SPC_PATH.open(newline="", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        for row_number, raw in enumerate(reader, start=2):
            mag = raw.get("mag", "")
            output.append({
                "event_key": f"SPC:{SPC_PATH.relative_to(ROOT)}:{row_number}:{raw.get('om', '')}",
                "source_file": str(SPC_PATH.relative_to(ROOT)), "source_row_number": row_number,
                "om": raw.get("om", ""), "year": raw.get("yr", ""), "date": raw.get("date", ""),
                "time": raw.get("time", ""), "state": raw.get("st", ""), "mag": mag,
                "start_lat": num(raw.get("slat")), "start_lon": num(raw.get("slon")),
                "end_lat": num(raw.get("elat")), "end_lon": num(raw.get("elon")),
                "length_miles": num(raw.get("len")), "fatalities": num(raw.get("fat")), "injuries": num(raw.get("inj")),
            })
    return output


def spc_index(rows: list[dict]) -> dict[tuple, list[dict]]:
    index = defaultdict(list)
    for row in rows:
        # Rating is evaluated per candidate below.  Indexing by rating here would
        # hide the important EF-segment versus whole-track scope difference.
        index[(row["year"], row["date"], row["state"])].append(row)
    return index


def reconcile_segments(segments: list[dict], spc_rows: list[dict]) -> tuple[list[dict], Counter]:
    index = spc_index(spc_rows)
    candidates_output = []
    statuses = Counter()
    for segment in segments:
        key = (segment["year"], segment["date"], segment["state_abbr"])
        candidates = []
        for spc in index.get(key, []):
            t1 = time_minutes(segment["date"], segment["begin_time_normalized"])
            t2 = time_minutes(spc["date"], spc["time"])
            time_diff = abs(t1 - t2) if t1 is not None and t2 is not None else None
            start_dist = haversine(segment["begin_latitude"], segment["begin_longitude"], spc["start_lat"], spc["start_lon"])
            end_dist = haversine(segment["end_latitude"], segment["end_longitude"], spc["end_lat"], spc["end_lon"])
            coordinate_dist = min(x for x in (start_dist, end_dist) if x is not None) if (start_dist is not None or end_dist is not None) else None
            same_rating = segment["mag_numeric"] == spc["mag"]
            # Bound the candidate set before calculating compatibility.  A
            # rating mismatch is retained only for a very close scope-difference
            # candidate, never as a strong whole-track match.
            if same_rating:
                if time_diff is not None:
                    # Provisional candidates must be close in both dimensions;
                    # a same-day tornado elsewhere in the state is not enough.
                    if time_diff > 60 or coordinate_dist is None or coordinate_dist > 25:
                        continue
                elif coordinate_dist is None or coordinate_dist > 10:
                    continue
            else:
                if time_diff is None or time_diff > 15 or coordinate_dist is None or coordinate_dist > 5:
                    continue
            length_compatible = True
            if segment["length_miles"] is not None and spc["length_miles"] is not None:
                # A county segment should not be longer than the whole track;
                # allow one mile for source rounding/revision differences.
                length_compatible = segment["length_miles"] <= spc["length_miles"] + 1.0
            casualty_compatible = True
            if segment["fatalities_total"] is not None and spc["fatalities"] is not None:
                casualty_compatible = casualty_compatible and segment["fatalities_total"] <= spc["fatalities"]
            if segment["injuries_total"] is not None and spc["injuries"] is not None:
                casualty_compatible = casualty_compatible and segment["injuries_total"] <= spc["injuries"]
            strong = bool(
                same_rating and time_diff is not None and time_diff <= 10
                and coordinate_dist is not None and coordinate_dist <= 2
                and length_compatible and casualty_compatible
            )
            score = (time_diff if time_diff is not None else 9999) / 10 + (coordinate_dist if coordinate_dist is not None else 9999) / 2
            candidate = {
                "ncei_event_key": segment["event_key"], "ncei_source_file": segment["source_file"],
                "ncei_source_row_number": segment["source_row_number"], "ncei_date": segment["date"],
                "ncei_state": segment["state_abbr"], "ncei_rating": segment["mag_numeric"],
                "spc_event_key": spc["event_key"], "spc_source_file": spc["source_file"],
                "spc_source_row_number": spc["source_row_number"], "spc_om": spc["om"],
                "spc_date": spc["date"], "spc_time": spc["time"], "spc_state": spc["state"], "spc_rating": spc["mag"],
                "time_difference_minutes": time_diff, "start_coordinate_distance_km": start_dist,
                "end_coordinate_distance_km": end_dist, "best_coordinate_distance_km": coordinate_dist,
                "rating_scope_difference_flag": int(not same_rating),
                "length_compatible_flag": int(length_compatible), "casualty_compatible_flag": int(casualty_compatible),
                "strong_candidate_flag": int(strong), "candidate_score": score,
                "match_limitation": "Candidate only; source clocks, segment scope, and revisions are not reconciled by this table",
            }
            candidates.append(candidate)
            candidates_output.append(candidate)
        candidates.sort(key=lambda row: (row["candidate_score"], row["spc_event_key"]))
        strong = [row for row in candidates if row["strong_candidate_flag"]]
        if len(strong) == 1:
            status = "unique_strong_candidate"
            best = strong[0]
            segment["spc_candidate_event_key"] = best["spc_event_key"]
        elif len(strong) > 1:
            status = "ambiguous_multiple_strong_candidates"
            best = strong[0]
        elif candidates:
            status = "provisional_candidate"
            best = candidates[0]
        else:
            status = "no_candidate_within_thresholds"
            best = None
        segment["spc_candidate_count"] = len(candidates)
        segment["spc_match_status"] = status
        statuses[status] += 1
        if best is not None:
            segment["best_time_difference_minutes"] = best["time_difference_minutes"]
            segment["best_coordinate_distance_km"] = best["best_coordinate_distance_km"]
    candidates_output.sort(key=lambda row: (row["ncei_event_key"], row["candidate_score"], row["spc_event_key"]))
    return candidates_output[:100000], statuses


def main() -> None:
    CURATED.mkdir(parents=True, exist_ok=True)
    records = source_records()
    spc_rows = load_spc()
    all_segments = []
    all_locations = []
    all_fatality_summaries = []
    location_fields = ["source_file", "source_url", "source_sha256", "source_row_number", "year", "event_key", "event_id", "episode_id", "location_index", "range", "azimuth", "location", "latitude", "longitude", "latitude2", "longitude2"]
    fatality_fields = ["year", "event_key", "event_id", "fatality_row_count", "fatality_date_counts", "fatality_type_counts", "source_file", "source_url"]
    summary_by_year = []
    other_event_location_rows = 0
    other_event_fatality_rows = 0
    for year in YEARS:
        details_path, details_record = source_path(year, "details", records)
        if details_path is None:
            summary_by_year.append({"year": year, "status": "details_not_acquired", "ncei_tornado_segments": 0})
            continue
        segments = read_details(year, details_path, details_record)
        event_ids = {row["event_id"] for row in segments}
        locations_path, locations_record = source_path(year, "locations", records)
        locations, unmatched_locations = read_locations(year, locations_path, locations_record, event_ids)
        fatalities_path, fatalities_record = source_path(year, "fatalities", records)
        fatalities, unmatched_fatalities = read_fatalities(year, fatalities_path, fatalities_record, event_ids)
        other_event_location_rows += unmatched_locations
        other_event_fatality_rows += unmatched_fatalities
        location_counts = Counter(row["event_id"] for row in locations)
        for segment in segments:
            segment["location_row_count"] = location_counts[segment["event_id"]]
            fatality = fatalities.get(segment["event_id"])
            segment["fatality_row_count"] = fatality["count"] if fatality else 0
            segment["fatality_date_counts"] = json.dumps(dict(fatality["dates"]), ensure_ascii=False, sort_keys=True) if fatality else ""
            segment["fatality_type_counts"] = json.dumps(dict(fatality["types"]), ensure_ascii=False, sort_keys=True) if fatality else ""
            if fatality:
                all_fatality_summaries.append({
                    "year": year, "event_key": segment["event_key"], "event_id": segment["event_id"],
                    "fatality_row_count": fatality["count"], "fatality_date_counts": json.dumps(dict(fatality["dates"]), ensure_ascii=False, sort_keys=True),
                    "fatality_type_counts": json.dumps(dict(fatality["types"]), ensure_ascii=False, sort_keys=True),
                    "source_file": fatalities_record.get("path", ""), "source_url": fatalities_record.get("url", BASE),
                })
        all_segments.extend(segments)
        all_locations.extend(locations)
        summary_by_year.append({
            "year": year, "status": "details_acquired", "ncei_tornado_segments": len(segments),
            "ncei_unique_event_ids": len(event_ids), "ncei_location_rows": len(locations),
            "ncei_fatality_rows_linked": sum(item["count"] for item in fatalities.values()),
            "ncei_location_rows_other_event_types": unmatched_locations, "ncei_fatality_rows_other_event_types": unmatched_fatalities,
            "spc_actual_rows_year": sum(row["year"] == year for row in spc_rows),
            "source_details": details_record.get("path", ""), "source_locations": locations_record.get("path", ""),
            "source_fatalities": fatalities_record.get("path", ""),
        })
    candidates, statuses = reconcile_segments(all_segments, spc_rows)
    all_segments.sort(key=lambda row: (row["year"], row["event_id"], row["source_row_number"]))
    all_locations.sort(key=lambda row: (row["year"], row["event_id"], int(num(row["location_index"]) or 0)))
    all_fatality_summaries.sort(key=lambda row: (row["year"], row["event_id"]))
    write_csv(CURATED / "ncei_tornado_segments.csv", all_segments, DETAIL_FIELDS)
    write_csv(CURATED / "ncei_tornado_locations.csv", all_locations, location_fields)
    write_csv(CURATED / "ncei_tornado_fatality_summary.csv", all_fatality_summaries, fatality_fields)
    candidate_fields = ["ncei_event_key", "ncei_source_file", "ncei_source_row_number", "ncei_date", "ncei_state", "ncei_rating", "spc_event_key", "spc_source_file", "spc_source_row_number", "spc_om", "spc_date", "spc_time", "spc_state", "spc_rating", "time_difference_minutes", "start_coordinate_distance_km", "end_coordinate_distance_km", "best_coordinate_distance_km", "rating_scope_difference_flag", "length_compatible_flag", "casualty_compatible_flag", "strong_candidate_flag", "candidate_score", "match_limitation"]
    write_csv(CURATED / "ncei_spc_candidates.csv", candidates, candidate_fields)
    for row in summary_by_year:
        year = row["year"]
        year_statuses = Counter(segment["spc_match_status"] for segment in all_segments if segment["year"] == year)
        row.update({f"match_{key}": value for key, value in year_statuses.items()})
    summary = {
        "scope": "NCEI tornado segments for nine SPC cross-check years; not a complete NCEI archive",
        "years": YEARS, "ncei_tornado_segments": len(all_segments), "ncei_location_rows": len(all_locations),
        "ncei_fatality_summary_rows": len(all_fatality_summaries), "spc_candidate_pairs": len(candidates),
        "match_status_counts": dict(sorted(statuses.items())), "by_year": summary_by_year,
        "location_rows_other_event_types": other_event_location_rows, "fatality_rows_other_event_types": other_event_fatality_rows,
        "limitations": [
            "NCEI EVENT_ID rows can be county/zone segments of one tornado; do not sum them as independent tornadoes without a segment grouping rule.",
            "SPC actual rows are whole tracks; candidate links are not a universal EVENT_ID/om crosswalk.",
            "Candidate matching uses same year/date/state, rating compatibility, source-clock and endpoint-distance thresholds; strong candidates additionally require length/casualty compatibility. It does not prove event identity.",
            "NCEI damage suffixes K/M/B are interpreted only for screening; no inflation adjustment or SPC loss merging is performed.",
            "Fatality output is aggregate only; individual fatality records are not needed for this catalog.",
            "Years outside the nine cross-check years are not represented in the NCEI tables and are explicitly not claimed as reconciled.",
        ],
    }
    write_json(CURATED / "ncei_reconciliation_summary.json", summary)
    report = ["# NCEI–SPC reconciliation (bounded cross-check)", "",
              "NCEI tornado segments are kept separate from SPC whole-track rows. Candidate links are diagnostic only; no source values are merged.", "",
              f"Total NCEI tornado segment rows: **{len(all_segments)}** across {len(YEARS)} years.", "",
              "| Year | NCEI segments | SPC actual rows | Unique strong candidates | Ambiguous strong | Provisional | No candidate |", "|---|---:|---:|---:|---:|---:|---:|"]
    for row in summary_by_year:
        report.append(f"| {row['year']} | {row.get('ncei_tornado_segments', 0)} | {row.get('spc_actual_rows_year', '')} | {row.get('match_unique_strong_candidate', 0)} | {row.get('match_ambiguous_multiple_strong_candidates', 0)} | {row.get('match_provisional_candidate', 0)} | {row.get('match_no_candidate_within_thresholds', 0)} |")
    report += ["", "## Limitations", ""] + [f"{i + 1}. {x}" for i, x in enumerate(summary["limitations"])]
    report += ["", "Files: `data/curated/ncei_tornado_segments.csv`, `ncei_tornado_locations.csv`, `ncei_tornado_fatality_summary.csv`, and `ncei_spc_candidates.csv`."]
    (ROOT / "NCEI_RECONCILIATION.md").write_text("\n".join(report) + "\n", encoding="utf-8")
    print(json.dumps({"segments": len(all_segments), "locations": len(all_locations), "fatality_summaries": len(all_fatality_summaries), "candidate_pairs": len(candidates), "match_status_counts": dict(statuses)}, indent=2))


if __name__ == "__main__":
    main()
