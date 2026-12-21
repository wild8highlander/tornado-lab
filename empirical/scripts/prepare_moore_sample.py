#!/usr/bin/env python3
"""Build a small, reproducible Moore 2013 empirical sample.

This script only curates downloaded source files.  It does not download data,
infer tangential tornado winds from radial radar velocity, or turn EF damage
ratings into measurements.  Run from any directory; paths are relative to the
project root.

Outputs are written below data/curated and figures/.  Py-ART is needed only for
the radar curation step.  The event and sounding outputs use the standard
library plus NumPy and BeautifulSoup.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import math
import os
import re
import sys
from datetime import datetime, timedelta, timezone
from pathlib import Path
from zoneinfo import ZoneInfo

import numpy as np
from bs4 import BeautifulSoup

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
CURATED = ROOT / "data" / "curated"
FIGURES = ROOT / "figures"
SPC_URL = "https://www.spc.noaa.gov/wcm/data/2013_torn.csv"
SPC_SPEC_URL = "https://www.spc.noaa.gov/wcm/data/SPC_severe_database_description.pdf"
NCEI_BASE = "https://www.ncei.noaa.gov/pub/data/swdi/stormevents/csvfiles/"
NCEI_DETAILS_FILE = "StormEvents_details-ftp_v1.0_d2013_c20260323.csv.gz"
NCEI_LOCATIONS_FILE = "StormEvents_locations-ftp_v1.0_d2013_c20260707.csv.gz"
NCEI_FATALITIES_FILE = "StormEvents_fatalities-ftp_v1.0_d2013_c20260323.csv.gz"
NEXRAD_FILE = "KTLX20130520_201643_V06.gz"
NEXRAD_URL = (
    "https://unidata-nexrad-level2.s3.amazonaws.com/2013/05/20/KTLX/"
    + NEXRAD_FILE
)
NWS_EVENT_URL = "https://www.weather.gov/oun/events-20130520"
NWS_ASSESSMENT_URL = "https://www.weather.gov/media/publications/assessments/13oklahoma_tornadoes.pdf"
NWS_STORMDATA_URL = "https://www.weather.gov/media/oun/stormdata/oun201305.pdf"
WYOMING_BASE = "https://weather.uwyo.edu/wsgi/sounding?"
UTC = timezone.utc
CDT = ZoneInfo("America/Chicago")


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def write_json(path: Path, value: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")


def write_csv(path: Path, rows: list[dict], fieldnames: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if fieldnames is None:
        fieldnames = list(rows[0]) if rows else []
    # Preserve missing observations as empty CSV fields rather than the string
    # "nan" (which can later be mistaken for a numeric observation).
    clean_rows = []
    for row in rows:
        clean = {}
        for key, value in row.items():
            if isinstance(value, float) and not math.isfinite(value):
                value = ""
            clean[key] = value
        clean_rows.append(clean)
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(clean_rows)


def read_csv(path: Path) -> list[dict]:
    with path.open(newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def read_gzip_csv(path: Path) -> list[dict]:
    with gzip.open(path, "rt", newline="", encoding="utf-8-sig", errors="replace") as f:
        return list(csv.DictReader(f))


def number(value: object) -> float | None:
    try:
        if value is None or str(value).strip() == "":
            return None
        result = float(value)
        return result if math.isfinite(result) else None
    except (TypeError, ValueError):
        return None


def parse_damage_usd(value: str) -> float | None:
    """Parse NCEI damage strings such as 2.00B, 125.00K, or 0.00K."""
    m = re.fullmatch(r"\s*([0-9]+(?:\.[0-9]+)?)\s*([KMB]?)\s*", value or "", re.I)
    if not m:
        return None
    multiplier = {"": 1.0, "K": 1e3, "M": 1e6, "B": 1e9}[m.group(2).upper()]
    return float(m.group(1)) * multiplier


def fixed_offset_datetime(date: str, time: str, offset_hours: float) -> datetime:
    """Interpret a database local clock using its stated fixed UTC offset."""
    naive = datetime.strptime(f"{date} {time}", "%Y-%m-%d %H:%M:%S")
    return naive.replace(tzinfo=timezone(timedelta(hours=offset_hours))).astimezone(UTC)


def ncei_datetime(row: dict, prefix: str) -> datetime:
    yyyymm = row[f"{prefix}_YEARMONTH"]
    date = f"{yyyymm[:4]}-{yyyymm[4:]}-{int(row[f'{prefix}_DAY']):02d}"
    time = row[f"{prefix}_TIME"].zfill(4)
    time = f"{time[:2]}:{time[2:]}:00"
    zone = row.get("CZ_TIMEZONE", "CST-6")
    m = re.search(r"([+-])(\d+(?:\.\d+)?)", zone)
    if m:
        offset = (1 if m.group(1) == "+" else -1) * float(m.group(2))
    elif zone.upper().startswith("CST"):
        offset = -6.0
    elif zone.upper().startswith("CDT"):
        offset = -5.0
    else:
        raise ValueError(f"unsupported NCEI timezone {zone!r}")
    return fixed_offset_datetime(date, time, offset)


def iso_z(value: datetime) -> str:
    return value.astimezone(UTC).strftime("%Y-%m-%dT%H:%M:%SZ")


def local_cdt(value: datetime) -> str:
    return value.astimezone(CDT).strftime("%Y-%m-%dT%H:%M:%S%z")


def prepare_event_records() -> dict:
    spc_path = RAW / "spc_2013_torn.csv"
    spc_rows = read_csv(spc_path)
    matches = [row for row in spc_rows if row.get("om") == "451537"]
    if len(matches) != 1:
        raise RuntimeError(f"expected one SPC om=451537 row, found {len(matches)}")
    spc = dict(matches[0])
    # SPC's format specification says tz=3 means CST.  The NCEI rows use
    # CST-6.  Keep this fixed-offset interpretation explicit; do not apply
    # daylight-saving conversion a second time.
    spc_start = fixed_offset_datetime(spc["date"], spc["time"], -6.0)
    spc["start_utc"] = iso_z(spc_start)
    spc["start_local_cdt"] = local_cdt(spc_start)
    spc["end_utc"] = ""  # The SPC whole-track row has no end-time field.
    spc["length_km"] = float(spc["len"]) * 1.609344
    spc["width_m"] = float(spc["wid"]) * 0.9144
    spc["property_loss_usd"] = float(spc["loss"]) * 1e6
    spc["record_scope"] = "whole_track_sg1_not_a_county_segment"
    spc["source_url"] = SPC_URL
    spc["time_zone_note"] = "SPC tz=3=CST per format specification; fixed UTC-6 interpretation"
    write_csv(CURATED / "moore_spc_whole_track.csv", [spc])

    details_path = RAW / NCEI_DETAILS_FILE
    details = read_gzip_csv(details_path)
    segments = [row for row in details if row.get("EVENT_ID") in {"451537", "451572"}]
    if {row["EVENT_ID"] for row in segments} != {"451537", "451572"}:
        raise RuntimeError("NCEI Moore county segments were not both found")
    segments.sort(key=lambda row: row["EVENT_ID"])
    segment_fields = [
        "EVENT_ID", "EPISODE_ID", "STATE", "CZ_NAME", "CZ_FIPS", "WFO",
        "BEGIN_YEARMONTH", "BEGIN_DAY", "BEGIN_TIME", "END_YEARMONTH", "END_DAY", "END_TIME",
        "CZ_TIMEZONE", "EVENT_TYPE", "TOR_F_SCALE", "TOR_LENGTH", "TOR_WIDTH",
        "DEATHS_DIRECT", "DEATHS_INDIRECT", "INJURIES_DIRECT", "INJURIES_INDIRECT",
        "DAMAGE_PROPERTY", "DAMAGE_CROPS", "SOURCE", "BEGIN_LOCATION", "END_LOCATION",
        "BEGIN_LAT", "BEGIN_LON", "END_LAT", "END_LON", "TOR_OTHER_CZ_NAME",
    ]
    segment_rows = []
    for row in segments:
        out = {key: row.get(key, "") for key in segment_fields}
        start = ncei_datetime(row, "BEGIN")
        end = ncei_datetime(row, "END")
        out.update({
            "start_utc": iso_z(start),
            "end_utc": iso_z(end),
            "start_local_cdt": local_cdt(start),
            "end_local_cdt": local_cdt(end),
            "length_km": float(row["TOR_LENGTH"]) * 1.609344,
            "width_m": float(row["TOR_WIDTH"]) * 0.9144,
            "ef_numeric": int(row["TOR_F_SCALE"].replace("EF", "")),
            "property_damage_usd": parse_damage_usd(row.get("DAMAGE_PROPERTY", "")),
            "source_url": NCEI_BASE + NCEI_DETAILS_FILE,
            "record_scope": "county_segment_not_separate_tornado",
        })
        segment_rows.append(out)
    write_csv(CURATED / "moore_ncei_segments.csv", segment_rows)

    locations_path = RAW / NCEI_LOCATIONS_FILE
    locations = [row for row in read_gzip_csv(locations_path) if row.get("EVENT_ID") in {"451537", "451572"}]
    locations.sort(key=lambda row: (row["EVENT_ID"], int(row["LOCATION_INDEX"])))
    location_rows = []
    for row in locations:
        out = {key: row.get(key, "") for key in [
            "EVENT_ID", "EPISODE_ID", "LOCATION_INDEX", "RANGE", "AZIMUTH", "LOCATION",
            "LATITUDE", "LONGITUDE", "LAT2", "LON2",
        ]}
        out["source_url"] = NCEI_BASE + NCEI_LOCATIONS_FILE
        location_rows.append(out)
    write_csv(CURATED / "moore_ncei_locations.csv", location_rows)

    fatalities_path = RAW / NCEI_FATALITIES_FILE
    fatalities = [row for row in read_gzip_csv(fatalities_path) if row.get("EVENT_ID") == "451572"]
    fatality_dates = sorted({row.get("FATALITY_DATE", "") for row in fatalities})
    # Only aggregate counts are curated.  Individual fatality records remain in
    # the raw public source and are not needed for model comparison.
    fatality_date_counts: dict[str, int] = {}
    for row in fatalities:
        date = row.get("FATALITY_DATE", "")
        fatality_date_counts[date] = fatality_date_counts.get(date, 0) + 1
    fatality_summary = {
        "event_id": "451572",
        "linked_fatality_rows": len(fatalities),
        "fatality_types": sorted({row.get("FATALITY_TYPE", "") for row in fatalities}),
        "fatality_dates": fatality_dates,
        "fatality_date_counts": dict(sorted(fatality_date_counts.items())),
        "date_qc": "23 rows are dated 05/20/2013 and one row is dated 08/01/2013; the count reconciles to 24, but the anomalous date is not silently corrected.",
        "curation_note": "Aggregate only; individual records are not used as physical indicators.",
        "source_url": NCEI_BASE + NCEI_FATALITIES_FILE,
    }

    by_id = {row["EVENT_ID"]: row for row in segments}
    first, second = by_id["451537"], by_id["451572"]
    length_sum = float(first["TOR_LENGTH"]) + float(second["TOR_LENGTH"])
    injury_sum = int(first["INJURIES_DIRECT"]) + int(second["INJURIES_DIRECT"])
    death_sum = int(first["DEATHS_DIRECT"]) + int(second["DEATHS_DIRECT"])
    start_utc = ncei_datetime(first, "BEGIN")
    end_utc = ncei_datetime(second, "END")
    checks = {
        "spc_om": spc["om"],
        "spc_record_scope": "whole track (ns=1, sn=1, sg=1)",
        "spc_county_fips": [spc["f1"], spc["f2"]],
        "ncei_event_ids": ["451537", "451572"],
        "ncei_counties": [first["CZ_NAME"], second["CZ_NAME"]],
        "ncei_ef_ratings": [first["TOR_F_SCALE"], second["TOR_F_SCALE"]],
        "length_sum_miles": length_sum,
        "spc_length_miles": float(spc["len"]),
        "length_matches": math.isclose(length_sum, float(spc["len"]), rel_tol=0, abs_tol=1e-9),
        "injury_sum": injury_sum,
        "spc_injuries": int(spc["inj"]),
        "injuries_match": injury_sum == int(spc["inj"]),
        "death_sum": death_sum,
        "spc_fatalities": int(spc["fat"]),
        "fatalities_match": death_sum == int(spc["fat"]),
        "maximum_ef_rating": max(first["TOR_F_SCALE"], second["TOR_F_SCALE"]),
        "spc_magnitude": spc["mag"],
        "coordinate_continuity": (
            first["END_LAT"] == second["BEGIN_LAT"] and first["END_LON"] == second["BEGIN_LON"]
        ),
        "spc_start_matches_first_segment": (
            spc["slat"] == first["BEGIN_LAT"] and spc["slon"] == first["BEGIN_LON"]
        ),
        "spc_end_matches_second_segment": (
            spc["elat"] == second["END_LAT"] and spc["elon"] == second["END_LON"]
        ),
        "spc_property_loss_million_usd": float(spc["loss"]),
        "ncei_property_damage_usd": parse_damage_usd(second["DAMAGE_PROPERTY"]),
        "property_loss_matches": math.isclose(float(spc["loss"]) * 1e6, parse_damage_usd(second["DAMAGE_PROPERTY"]), rel_tol=0, abs_tol=1),
        "utc_start": iso_z(start_utc),
        "utc_end": iso_z(end_utc),
        "local_cdt_start": local_cdt(start_utc),
        "local_cdt_end": local_cdt(end_utc),
        "linked_fatality_rows": len(fatalities),
    }
    reconciliation = {
        "event": "Newcastle-Moore tornado, Oklahoma, 2013-05-20",
        "checks": checks,
        "time_conversion": {
            "spc_tz_code": spc["tz"],
            "spc_specification": "tz=3 means CST; see SPC_severe_database_description.pdf",
            "ncei_timezone": first["CZ_TIMEZONE"],
            "fixed_offset_hours": -6,
            "utc_start": iso_z(start_utc),
            "utc_end": iso_z(end_utc),
            "america_chicago_start": local_cdt(start_utc),
            "america_chicago_end": local_cdt(end_utc),
            "note": "The database clock is interpreted with its stated fixed CST-6 offset. America/Chicago is shown separately as local daylight time; do not apply DST twice.",
        },
        "fatalities_file": fatality_summary,
        "source_time_qc": {
            "conversion_policy": "The SPC/NCEI database clocks are converted with their stated fixed UTC-6 offset. The resulting America/Chicago values are shown separately as CDT; DST is not applied twice.",
            "nws_event_page": {
                "url": NWS_EVENT_URL,
                "status": "mixed_source_labels_retained",
                "observations": [
                    "The final table heading is Time (CST), with the Moore row listed as 1356-1435.",
                    "The narrative includes '1:56 PM CST (2:56 PM CDT)' and fast facts give 2:56 PM-3:35 PM CDT.",
                ],
            },
            "nws_assessment": {
                "url": NWS_ASSESSMENT_URL,
                "page": 12,
                "status": "separate_document_convention",
                "statement": "All times referenced through the remainder of the document are in Central Daylight Time unless otherwise identified.",
            },
            "nws_storm_data": {
                "url": NWS_STORMDATA_URL,
                "page": 14,
                "status": "database_segment_labels",
                "statement": "The McClain and Cleveland segments are printed with CST times 13:56-14:04 and 14:04-14:35.",
            },
            "qc_note": "These source-specific labels are preserved. The fixed-offset UTC conversion is reproducible, but this project does not claim that every NWS webpage uses one consistent local-time label.",
        },
        "important_distinctions": [
            "SPC om is a tornado number, not a universal NCEI EVENT_ID crosswalk.",
            "The SPC row is the whole track; NCEI has two county segments for this event.",
            "EF ratings are damage-based ratings, not radar velocity or direct 10-m/3-s wind measurements.",
            "NWS event-page rounded values (about 14 miles) and research-survey rounded values (about 23 km) are not substituted for the database values.",
        ],
        "sources": [
            SPC_URL, SPC_SPEC_URL, NCEI_BASE + NCEI_DETAILS_FILE,
            NCEI_BASE + NCEI_LOCATIONS_FILE, NWS_EVENT_URL,
            NWS_ASSESSMENT_URL, NWS_STORMDATA_URL,
        ],
    }
    write_json(CURATED / "moore_event_reconciliation.json", reconciliation)
    return {"spc": spc, "segments": segment_rows, "reconciliation": reconciliation}


SOUNDING_COLUMNS = [
    "pressure_hpa", "height_m", "temperature_c", "dewpoint_c", "rh_percent",
    "mixing_ratio_g_kg", "wind_direction_deg", "wind_speed_m_s", "theta_k",
    "theta_e_k", "theta_v_k",
]


def parse_wyoming(path: Path) -> tuple[list[dict], dict, str]:
    soup = BeautifulSoup(path.read_text(encoding="utf-8", errors="replace"), "html.parser")
    lines = soup.get_text("\n", strip=True).splitlines()
    header_index = next(i for i, line in enumerate(lines) if line.startswith("Observations for Station"))
    header = lines[header_index]
    m = re.search(r"Station\s+(\d+)\s+at\s+(\d+)\s+UTC\s+(\d+)\s+May\s+(\d{4})", header)
    if not m:
        raise ValueError(f"cannot parse Wyoming header in {path}: {header}")
    station_id, hour, day, year = m.group(1), int(m.group(2)), int(m.group(3)), int(m.group(4))
    station_name = lines[header_index + 1]
    location_text = "\n".join(lines[header_index + 1:header_index + 5])
    lat = float(re.search(r"Latitude:\s*([-0-9.]+)", location_text).group(1))
    lon = float(re.search(r"Longitude:\s*([-0-9.]+)", location_text).group(1))
    elevation = float(re.search(r"Station Elevation\s+([-0-9.]+)", soup.get_text(" ", strip=True)).group(1))
    observation = datetime(year, 5, day, hour, tzinfo=UTC)
    pre = soup.find("pre")
    if pre is None:
        raise ValueError(f"no profile in {path}")
    profile = []
    for line in pre.get_text().splitlines():
        if len(line) < 70 or not re.match(r"^\s*-?\d+(?:\.\d+)?\s+-?\d+", line):
            continue
        values = []
        for j in range(11):
            token = line[j * 7:(j + 1) * 7].strip()
            values.append(float(token) if token else math.nan)
        if not (0 < values[0] < 1100 and values[1] >= 0):
            continue
        row = dict(zip(SOUNDING_COLUMNS, values))
        row.update({
            "station_id": station_id,
            "station_name": station_name,
            "station_latitude": lat,
            "station_longitude": lon,
            "station_elevation_m": elevation,
            "observation_utc": iso_z(observation),
            "height_agl_m": values[1] - elevation,
            "source_file": str(path.relative_to(ROOT)),
            "source_url": WYOMING_BASE + f"datetime={year}-05-{day:02d}%20{hour:02d}%3A00%3A00&id={station_id}&type=TEXT%3ALIST",
            "observation_type": "observed_radiosonde_profile",
        })
        profile.append(row)
    if not profile:
        raise ValueError(f"no numeric profile rows in {path}")
    text = soup.get_text(" ", strip=True)
    patterns = {
        "showalter_index_c": r"\bSHOW\s+Showalter Index\s+(-?[0-9.]+)",
        "virtual_lifted_index_c": r"\bLFVT\s+Virtual Lifted Index\s+(-?[0-9.]+)",
        "sweat_index": r"\bSWET\s+SWEAT Index\s+(-?[0-9.]+)",
        "k_index_c": r"\bKINX\s+K Index\s+(-?[0-9.]+)",
        "cross_totals_c": r"\bCTOT\s+Cross Totals\s+(-?[0-9.]+)",
        "vertical_totals_c": r"\bVTOT\s+Vertical Totals\s+(-?[0-9.]+)",
        "total_totals_c": r"\bTOTL\s+Total Totals\s+(-?[0-9.]+)",
        "downdraft_cape_j_kg": r"\bDCAPE\s+Downward CAPE\s+(-?[0-9.]+)",
        "most_unstable_cape_j_kg": r"\bMUCAPE\s+Most Unstable CAPE\s+(-?[0-9.]+)",
        "most_unstable_cin_j_kg": r"\bMUCIN\s+Most Unstable CIN\s+(-?[0-9.]+)",
        "lcl_pressure_hpa": r"\bLCLP\s+Lifted Condensation Level\s+(-?[0-9.]+)",
        "lcl_height_m": r"\bLCLZ\s+Height of the Lifted Condensation Level\s+(-?[0-9.]+)",
        "precipitable_water_mm": r"\bPWAT\s+Precipitable Water\s+(-?[0-9.]+)",
    }
    indices: dict[str, object] = {
        "station_id": station_id,
        "station_name": station_name,
        "station_latitude": lat,
        "station_longitude": lon,
        "station_elevation_m": elevation,
        "observation_utc": iso_z(observation),
        "profile_level_count": len(profile),
        "source_file": str(path.relative_to(ROOT)),
        "source_url": WYOMING_BASE + f"datetime={year}-05-{day:02d}%20{hour:02d}%3A00%3A00&id={station_id}&type=TEXT%3ALIST",
        "observation_type": "observed_radiosonde_indices",
    }
    for key, pattern in patterns.items():
        match = re.search(pattern, text)
        indices[key] = float(match.group(1)) if match else None
    # Derive a bulk wind difference from the observed wind vectors.  This is
    # deliberately not labelled as an official SPC STP/SCP calculation.
    heights = np.array([row["height_agl_m"] for row in profile], dtype=float)
    speeds = np.array([row["wind_speed_m_s"] for row in profile], dtype=float)
    directions = np.array([row["wind_direction_deg"] for row in profile], dtype=float)
    valid = np.isfinite(speeds) & np.isfinite(directions)
    u = -speeds[valid] * np.sin(np.radians(directions[valid]))
    v = -speeds[valid] * np.cos(np.radians(directions[valid]))
    hvalid = heights[valid]
    order = np.argsort(hvalid)
    hvalid, u, v = hvalid[order], u[order], v[order]
    target = 6000.0
    if hvalid[0] <= target <= hvalid[-1]:
        u6 = float(np.interp(target, hvalid, u))
        v6 = float(np.interp(target, hvalid, v))
        indices["bulk_wind_difference_0_6km_agl_m_s"] = float(math.hypot(u6 - u[0], v6 - v[0]))
        indices["bulk_shear_derivation"] = "linear interpolation of observed wind vectors; lowest level is 0 m AGL; not SPC STP"
    else:
        indices["bulk_wind_difference_0_6km_agl_m_s"] = None
        indices["bulk_shear_derivation"] = "not available: profile does not bracket 6 km AGL"
    return profile, indices, str(path.relative_to(ROOT))


def prepare_soundings() -> dict:
    profile_rows: list[dict] = []
    index_rows: list[dict] = []
    for hour in (12, 18):
        path = RAW / f"wyoming_oun_20130520_{hour:02d}00.html"
        profile, indices, _ = parse_wyoming(path)
        profile_rows.extend(profile)
        index_rows.append(indices)
    write_csv(CURATED / "moore_soundings.csv", profile_rows)
    write_csv(CURATED / "moore_sounding_indices.csv", index_rows)
    return {"profiles": profile_rows, "indices": index_rows}


def finite_stats(values: np.ndarray) -> dict:
    array = np.asarray(values, dtype=float)
    array = array[np.isfinite(array)]
    if array.size == 0:
        return {"valid_gates": 0, "min": None, "max": None, "mean": None, "p99": None}
    return {
        "valid_gates": int(array.size),
        "min": float(np.min(array)),
        "max": float(np.max(array)),
        "mean": float(np.mean(array)),
        "p99": float(np.percentile(array, 99)),
    }


def beam_height_m(range_m: np.ndarray, elevation_deg: np.ndarray, radar_altitude_m: float) -> np.ndarray:
    """Approximate 4/3-Earth-radius beam height, including radar altitude."""
    effective_radius = 4.0 / 3.0 * 6_371_000.0
    theta = np.radians(elevation_deg)
    return radar_altitude_m + np.sqrt(
        range_m**2 + effective_radius**2 + 2 * range_m * effective_radius * np.sin(theta)
    ) - effective_radius


def prepare_radar(sweeps: list[int], min_range_m: float, max_range_m: float,
                  azimuth_stride: int, range_stride: int, candidates: int) -> dict:
    os.environ.setdefault("MPLCONFIGDIR", "/tmp/tornado-empirical-mpl")
    Path(os.environ["MPLCONFIGDIR"]).mkdir(parents=True, exist_ok=True)
    try:
        import pyart
    except ImportError as exc:
        raise RuntimeError("Py-ART is required for radar curation; install requirements.txt") from exc
    archive = RAW / "KTLX20130520_201643_V06.ar2v"
    radar_path = archive if archive.exists() else RAW / NEXRAD_FILE
    radar = pyart.io.read_nexrad_archive(str(radar_path))
    match = re.search(r"seconds since ([0-9T:\-]+Z)", radar.time["units"])
    if not match:
        raise ValueError("cannot parse NEXRAD time units")
    volume_start = datetime.fromisoformat(match.group(1).replace("Z", "+00:00"))
    volume_end = volume_start + timedelta(seconds=float(np.max(radar.time["data"])))
    radar_lat = float(np.ravel(radar.latitude["data"])[0])
    radar_lon = float(np.ravel(radar.longitude["data"])[0])
    radar_alt = float(np.ravel(radar.altitude["data"])[0])
    all_ranges = np.asarray(radar.range["data"], dtype=float)
    selected_range_indices = np.where((all_ranges >= min_range_m) & (all_ranges <= max_range_m))[0]
    if not len(selected_range_indices):
        raise ValueError("no radar gates in requested range")
    ranges = all_ranges[selected_range_indices]
    arrays: dict[str, np.ndarray] = {
        "range_m": ranges,
        "radar_latitude": np.array([radar_lat]),
        "radar_longitude": np.array([radar_lon]),
        "radar_altitude_m": np.array([radar_alt]),
    }
    summary: dict[str, object] = {
        "source_url": NEXRAD_URL,
        "source_file": str(radar_path.relative_to(ROOT)),
        "source_sha256": sha256(RAW / NEXRAD_FILE),
        "raw_archive_sha256": sha256(archive) if archive.exists() else None,
        "volume_start_utc": iso_z(volume_start),
        "volume_end_utc": iso_z(volume_end),
        "radar": {"id": "KTLX", "latitude": radar_lat, "longitude": radar_lon, "altitude_m": radar_alt},
        "sample_range_m": [float(ranges[0]), float(ranges[-1])],
        "sweeps": [],
        "units": {
            "reflectivity": "dBZ", "velocity": "m/s radial velocity (not tangential wind)",
            "spectrum_width": "m/s", "differential_reflectivity": "dB",
            "cross_correlation_ratio": "dimensionless", "differential_phase": "degrees",
        },
        "limitations": [
            "Level II radial velocity is measured along the radar beam at finite range, pulse volume, and beam height.",
            "No dealiasing, storm-motion removal, or conversion to tangential/10-m/3-second wind is performed.",
            "In this split-cut volume, low sweeps can contain different moments in adjacent sweeps; do not collocate them as simultaneous measurements.",
            "Low rho_hv/high reflectivity gates are screening candidates only, not a confirmed tornado debris signature.",
        ],
    }
    field_names = [
        "reflectivity", "velocity", "spectrum_width", "differential_reflectivity",
        "cross_correlation_ratio", "differential_phase",
    ]
    csv_rows: list[dict] = []
    candidate_rows: list[dict] = []
    for sweep in sweeps:
        if sweep < 0 or sweep >= radar.nsweeps:
            raise ValueError(f"sweep {sweep} outside 0..{radar.nsweeps - 1}")
        sl = radar.get_slice(sweep)
        az = np.asarray(radar.azimuth["data"][sl], dtype=float)
        el = np.asarray(radar.elevation["data"][sl], dtype=float)
        time_offset = np.asarray(radar.time["data"][sl], dtype=float)
        nyquist = np.asarray(radar.instrument_parameters["nyquist_velocity"]["data"][sl], dtype=float)
        arrays[f"sweep{sweep}_azimuth_deg"] = az
        arrays[f"sweep{sweep}_elevation_deg"] = el
        arrays[f"sweep{sweep}_time_offset_s"] = time_offset
        arrays[f"sweep{sweep}_nyquist_velocity_m_s"] = nyquist
        sweep_summary: dict[str, object] = {
            "sweep_index": sweep,
            "target_fixed_angle_deg": float(radar.fixed_angle["data"][sweep]),
            "mean_elevation_deg": float(np.mean(el)),
            "ray_count": int(len(az)),
            "nyquist_velocity_m_s": finite_stats(nyquist),
            "field_statistics_scope": "selected range gates; see sample_range_m",
            "fields": {},
        }
        field_data: dict[str, np.ndarray] = {}
        for field in field_names:
            full = radar.fields[field]["data"][sl]
            cropped = full[:, selected_range_indices]
            mask = np.ma.getmaskarray(cropped)
            values = np.ma.filled(cropped, np.nan).astype(np.float32)
            arrays[f"sweep{sweep}_{field}"] = values
            arrays[f"sweep{sweep}_{field}_mask"] = mask.astype(bool)
            field_data[field] = values
            sweep_summary["fields"][field] = {
                **finite_stats(values),
                "units": radar.fields[field].get("units", ""),
                "long_name": radar.fields[field].get("long_name", ""),
            }
        # Deterministic, decimated CSV sample for easy inspection.  The NPZ
        # retains every ray and every selected range gate.
        for i in range(0, len(az), azimuth_stride):
            for j in range(0, len(ranges), range_stride):
                row_values = {field: field_data[field][i, j] for field in field_names}
                if not any(np.isfinite(value) for value in row_values.values()):
                    continue
                range_m = float(ranges[j])
                azimuth = float(az[i])
                elevation = float(el[i])
                row = {
                    "sweep_index": sweep,
                    "ray_index": i,
                    "gate_index": int(selected_range_indices[j]),
                    "ray_time_utc": iso_z(volume_start + timedelta(seconds=float(time_offset[i]))),
                    "range_m": range_m,
                    "azimuth_deg": azimuth,
                    "elevation_deg": elevation,
                    "x_km_east_of_radar": range_m * math.sin(math.radians(azimuth)) / 1000,
                    "y_km_north_of_radar": range_m * math.cos(math.radians(azimuth)) / 1000,
                    "beam_height_m_approx": float(beam_height_m(range_m, elevation, radar_alt)),
                }
                for field, key in [
                    ("reflectivity", "reflectivity_dbz"), ("velocity", "radial_velocity_m_s"),
                    ("spectrum_width", "spectrum_width_m_s"),
                    ("differential_reflectivity", "differential_reflectivity_db"),
                    ("cross_correlation_ratio", "cross_correlation_ratio"),
                    ("differential_phase", "differential_phase_deg"),
                ]:
                    value = row_values[field]
                    row[key] = float(value) if np.isfinite(value) else ""
                csv_rows.append(row)
        # Keep a bounded set of explicitly labelled screening candidates.
        for i in range(len(az)):
            for j in range(len(ranges)):
                z = float(field_data["reflectivity"][i, j])
                velocity = float(field_data["velocity"][i, j])
                rho = float(field_data["cross_correlation_ratio"][i, j])
                types = []
                if np.isfinite(z) and z >= 40:
                    types.append("high_reflectivity_screen")
                if np.isfinite(velocity) and abs(velocity) >= 15:
                    types.append("high_absolute_radial_velocity_screen")
                if np.isfinite(rho) and rho < 0.8 and np.isfinite(z) and z >= 20:
                    types.append("low_rho_hv_high_reflectivity_screen")
                if not types:
                    continue
                range_m = float(ranges[j])
                azimuth = float(az[i])
                elevation = float(el[i])
                for kind in types:
                    candidate_rows.append({
                        "candidate_type": kind,
                        "sweep_index": sweep,
                        "ray_index": i,
                        "gate_index": int(selected_range_indices[j]),
                        "ray_time_utc": iso_z(volume_start + timedelta(seconds=float(time_offset[i]))),
                        "range_m": range_m,
                        "azimuth_deg": azimuth,
                        "elevation_deg": elevation,
                        "x_km_east_of_radar": range_m * math.sin(math.radians(azimuth)) / 1000,
                        "y_km_north_of_radar": range_m * math.cos(math.radians(azimuth)) / 1000,
                        "beam_height_m_approx": float(beam_height_m(range_m, elevation, radar_alt)),
                        "reflectivity_dbz": z if np.isfinite(z) else "",
                        "radial_velocity_m_s": velocity if np.isfinite(velocity) else "",
                        "cross_correlation_ratio": rho if np.isfinite(rho) else "",
                        "screening_note": "not a confirmed debris signature; radial velocity is not tangential wind",
                    })
        sweep_summary["screening_counts_in_sample_range"] = {
            "reflectivity_ge_40_dbz": int(np.sum(field_data["reflectivity"] >= 40)),
            "absolute_radial_velocity_ge_15_m_s": int(np.sum(np.abs(field_data["velocity"]) >= 15)),
            "rho_hv_lt_0_8_and_reflectivity_ge_20_dbz": int(np.sum(
                (field_data["cross_correlation_ratio"] < 0.8) & (field_data["reflectivity"] >= 20)
            )),
        }
        summary["sweeps"].append(sweep_summary)
    # Stable ordering makes candidate output reproducible and bounded.
    candidate_rows.sort(key=lambda row: (row["candidate_type"], row["sweep_index"], row["ray_index"], row["gate_index"]))
    candidate_rows = candidate_rows[: candidates * 3]
    write_csv(CURATED / "ktlx_20130520_201643_gate_sample.csv", csv_rows)
    write_csv(CURATED / "ktlx_20130520_201643_screening_candidates.csv", candidate_rows)
    arrays["source_url"] = np.array(NEXRAD_URL)
    arrays["volume_start_utc"] = np.array(iso_z(volume_start))
    arrays["volume_end_utc"] = np.array(iso_z(volume_end))
    arrays["sweep_indices"] = np.array(sweeps, dtype=int)
    npz_path = CURATED / "ktlx_20130520_201643_low_sweeps.npz"
    np.savez_compressed(npz_path, **arrays)
    summary["curated_npz"] = str(npz_path.relative_to(ROOT))
    summary["curated_npz_sha256"] = sha256(npz_path)
    summary["gate_sample_rows"] = len(csv_rows)
    summary["screening_candidate_rows_written"] = len(candidate_rows)
    write_json(CURATED / "ktlx_20130520_201643_summary.json", summary)
    make_radar_figure(radar, sweeps, selected_range_indices, volume_start, summary)
    return summary


def make_radar_figure(radar, sweeps: list[int], range_indices: np.ndarray, volume_start: datetime, summary: dict) -> None:
    """Save a local diagnostic figure; it is not a wind-validation plot."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    if not sweeps:
        return
    fig, axes = plt.subplots(1, len(sweeps), figsize=(7 * len(sweeps), 6), squeeze=False)
    ranges = np.asarray(radar.range["data"])[range_indices]
    for ax, sweep in zip(axes[0], sweeps):
        sl = radar.get_slice(sweep)
        az = np.asarray(radar.azimuth["data"][sl], dtype=float)
        x = ranges[None, :] * np.sin(np.radians(az[:, None])) / 1000
        y = ranges[None, :] * np.cos(np.radians(az[:, None])) / 1000
        field = "reflectivity" if sweep == sweeps[0] else "velocity"
        values = np.ma.filled(radar.fields[field]["data"][sl][:, range_indices], np.nan)
        points = ax.scatter(x.ravel(), y.ravel(), c=values.ravel(), s=3, cmap="viridis" if field == "reflectivity" else "RdBu_r")
        ax.set_aspect("equal", adjustable="box")
        ax.set_xlabel("km east of KTLX")
        ax.set_ylabel("km north of KTLX")
        ax.set_title(f"Sweep {sweep}: {field}\n{iso_z(volume_start)}")
        fig.colorbar(points, ax=ax, label="dBZ" if field == "reflectivity" else "radial m/s")
    fig.suptitle("KTLX Moore volume: radar observables only; not tangential tornado winds")
    fig.tight_layout()
    FIGURES.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGURES / "ktlx_20130520_201643_low_sweeps.png", dpi=140)
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--skip-radar", action="store_true", help="curate event and sounding files only")
    parser.add_argument("--sweeps", default="0,1", help="comma-separated NEXRAD sweep indices (default: 0,1)")
    parser.add_argument("--min-range-m", type=float, default=5000)
    parser.add_argument("--max-range-m", type=float, default=100000)
    parser.add_argument("--azimuth-stride", type=int, default=4)
    parser.add_argument("--range-stride", type=int, default=4)
    parser.add_argument("--candidates-per-type", type=int, default=200)
    args = parser.parse_args()
    CURATED.mkdir(parents=True, exist_ok=True)
    event = prepare_event_records()
    soundings = prepare_soundings()
    result: dict[str, object] = {
        "event": event["reconciliation"],
        "sounding_profile_rows": len(soundings["profiles"]),
        "sounding_indices": soundings["indices"],
    }
    if not args.skip_radar:
        sweeps = [int(x) for x in args.sweeps.split(",") if x.strip()]
        result["radar"] = prepare_radar(
            sweeps, args.min_range_m, args.max_range_m,
            max(1, args.azimuth_stride), max(1, args.range_stride), max(1, args.candidates_per_type),
        )
    write_json(CURATED / "prepare_summary.json", result)
    print(json.dumps({
        "curated_directory": str(CURATED),
        "event_checks": event["reconciliation"]["checks"],
        "sounding_profile_rows": len(soundings["profiles"]),
        "radar": result.get("radar", "skipped"),
    }, indent=2, ensure_ascii=False, allow_nan=False))


if __name__ == "__main__":
    main()
