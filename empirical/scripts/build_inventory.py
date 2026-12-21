#!/usr/bin/env python3
"""Create a source-linked inventory and checksum manifest for the Moore sample.

Remote-only leads are deliberately marked not downloaded.  No account, token,
or credentials are used.  Sizes and hashes describe local files only.
"""
from __future__ import annotations

import csv
import hashlib
import json
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
CURATED = ROOT / "data" / "curated"
NCEI_BASE = "https://www.ncei.noaa.gov/pub/data/swdi/stormevents/csvfiles/"


def digest(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def entry(source_id: str, category: str, title: str, url: str, coverage: str,
          variables: str, fmt: str, local: str = "", status: str = "reference_only_not_downloaded",
          usage: str = "See source terms; cite the provider.", limitations: str = "",
          related: str = "", related_urls: str = "") -> dict:
    return {
        "source_id": source_id, "category": category, "title": title, "url": url,
        "coverage": coverage, "variables": variables, "format": fmt,
        "local_path": local, "related_local_paths": related, "related_urls": related_urls,
        "download_status": status, "usage_terms": usage, "limitations": limitations,
    }


def sources() -> list[dict]:
    rows = [
        entry(
            "spc_2013_torn", "damage_report / storm database",
            "SPC 2013 tornado CSV", "https://www.spc.noaa.gov/wcm/data/2013_torn.csv",
            "Local file contains 2013 records; parent database covers 1950–2025.",
            "om, date/time/tz, EF magnitude, injuries/fatalities, loss, coordinates, path length/width, county FIPS, ns/sn/sg",
            "CSV", "data/raw/spc_2013_torn.csv", "downloaded",
            "NOAA/NWS source; read the SPC format specification and change log; monetary loss needs caution.",
            "Whole-track and segment flags matter. EF is damage-based, not a direct wind measurement. Times are converted to CST by the specification.",
            "data/curated/moore_spc_whole_track.csv",
        ),
        entry(
            "spc_format_spec", "methodology / schema",
            "SPC severe database description and tornado field specification",
            "https://www.spc.noaa.gov/wcm/data/SPC_severe_database_description.pdf",
            "Schema documentation; document last updated 2010-04-07.",
            "om meaning, tz=3=CST, mag=-9 unknown, len miles, wid yards, ns/sn/sg segment conventions",
            "PDF", "data/raw/SPC_severe_database_description.pdf", "downloaded",
            "NOAA/SPC documentation; cite source.",
            "The om field is a tornado number, not a universal NCEI EVENT_ID crosswalk.",
        ),
        entry(
            "spc_wcm_index", "source index / database parent",
            "SPC Maps, Graphics, and Data page", "https://www.spc.noaa.gov/wcm/",
            "Parent index for SPC severe-database files and related products.",
            "Links to tornado/severe database files, documentation, and climatology",
            "HTML", "data/raw/spc_wcm.html", "downloaded",
            "NOAA/SPC source; cite the specific dataset rather than the index alone.",
            "The index warns that database losses/events may be inaccurate; use the format specification and change log.",
        ),
        entry(
            "ncei_details_2013", "damage_report / storm events",
            "NCEI Storm Events details, 2013", "https://www.ncei.noaa.gov/pub/data/swdi/stormevents/csvfiles/StormEvents_details-ftp_v1.0_d2013_c20260323.csv.gz",
            "2013 US storm-event records; county/zone event segments.",
            "EVENT_ID, county, begin/end time and timezone, EF scale, length/width, casualties, damage, coordinates, narratives",
            "CSV.gz", "data/raw/StormEvents_details-ftp_v1.0_d2013_c20260323.csv.gz", "downloaded",
            "NOAA/NCEI source; cite dataset and creation date.",
            "A tornado crossing counties can have multiple event IDs; do not count segments as separate tornadoes. Records can be revised.",
            "data/curated/moore_ncei_segments.csv; data/curated/moore_event_reconciliation.json",
        ),
        entry(
            "ncei_locations_2013", "damage_report / track geometry",
            "NCEI Storm Events locations, 2013", "https://www.ncei.noaa.gov/pub/data/swdi/stormevents/csvfiles/StormEvents_locations-ftp_v1.0_d2013_c20260707.csv.gz",
            "2013 event location points and segment endpoints.",
            "EVENT_ID, location index, range/azimuth, latitude/longitude",
            "CSV.gz", "data/raw/StormEvents_locations-ftp_v1.0_d2013_c20260707.csv.gz", "downloaded",
            "NOAA/NCEI source; cite dataset and creation date.",
            "Endpoints are event-record geometry, not a high-resolution tornado-track measurement.",
            "data/curated/moore_ncei_locations.csv",
        ),
        entry(
            "ncei_fatalities_2013", "damage_report / aggregate impact",
            "NCEI Storm Events fatalities, 2013", "https://www.ncei.noaa.gov/pub/data/swdi/stormevents/csvfiles/StormEvents_fatalities-ftp_v1.0_d2013_c20260323.csv.gz",
            "2013 fatality records linked by EVENT_ID.",
            "EVENT_ID and fatality metadata; curated sample stores aggregate count only",
            "CSV.gz", "data/raw/StormEvents_fatalities-ftp_v1.0_d2013_c20260323.csv.gz", "downloaded",
            "NOAA/NCEI public source; handle individual records respectfully.",
            "Not a physical wind observation; one linked row has a later date and should not be silently treated as a same-day fatality.",
        ),
        entry(
            "ncei_csv_index", "source index / storm events",
            "NCEI Storm Events CSV file index", NCEI_BASE,
            "Index of available Storm Events CSV.GZ files by year and creation date.",
            "Details, locations, and fatalities file names and download links",
            "HTML", "data/raw/ncei_csv_index.html", "downloaded",
            "NOAA/NCEI public source; cite the specific file and creation date.",
            "An index entry is not itself an observation; the downloaded year-specific files govern the curated sample.",
        ),
        entry(
            "nws_moore_event", "official event context / final record",
            "NWS Norman: The Tornado Outbreak of May 20, 2013",
            "https://www.weather.gov/oun/events-20130520",
            "Final event summary, damage-survey links, radar imagery and products for the 2013-05-20 outbreak.",
            "Final tornado table, radar loops, damage-survey and storm-data links",
            "HTML", "data/raw/nws_moore.html", "downloaded",
            "Official NWS page; third-party photo credits apply.",
            "Preliminary local storm reports on the page are not mixed with the final record.",
        ),
        entry(
            "nws_assessment", "official event context / assessment",
            "NWS Service Assessment: May 2013 Oklahoma Tornadoes and Flash Flooding",
            "https://www.weather.gov/media/publications/assessments/13oklahoma_tornadoes.pdf",
            "March 2014 assessment of May 19, 20 and 31 events.",
            "Event overview, special rawinsonde context, radar/mesonet discussion, EF-scale discussion",
            "PDF", "data/raw/nws_assessment.pdf", "downloaded",
            "Official NWS report; third-party photo credits apply.",
            "Assessment context is not a tornado-scale initial/boundary condition.",
        ),
        entry(
            "nws_stormdata", "official damage report",
            "NWS Norman Storm Data and Unusual Weather Phenomena, May 2013",
            "https://www.weather.gov/media/oun/stormdata/oun201305.pdf",
            "May 2013 Norman storm-data report.",
            "County segments, EF ratings, path length/width, casualties and narratives",
            "PDF", "data/raw/nws_stormdata.pdf", "downloaded",
            "Official NWS report; cite source.",
            "Damage ratings and narrative estimates are distinct from radar observables.",
        ),
        entry(
            "burgess_damage_survey", "peer-reviewed damage survey",
            "Burgess et al.: 20 May 2013 Moore, Oklahoma Tornado: Damage Survey and Analysis",
            "https://doi.org/10.1175/WAF-D-14-00039.1",
            "2014 Weather and Forecasting damage survey; citation and abstract used.",
            "Survey counts, EF distribution, path/width context, damage-indicator methodology",
            "Journal article / DOI", "", "citation_only_not_downloaded",
            "AMS copyright; cite the article and do not treat the abstract as a raw DAT dataset.",
            "Rounded research-survey path values are not substituted for official database values; raw structure-level DAT data are not included.",
        ),
        entry(
            "atkins_integrated_analysis", "peer-reviewed radar/damage analysis",
            "Atkins et al.: integrated damage, visual, and radar analysis of the 2013 Moore EF5 tornado",
            "https://doi.org/10.1175/BAMS-D-14-00033.1",
            "2014 BAMS analysis; citation/abstract lead.",
            "Damage path, visual funnel, tree-fall convergence, KTLX debris-signature discussion",
            "Journal article / DOI", "", "citation_only_not_downloaded",
            "AMS copyright; cite the article.",
            "A debris signature is not a direct EF-scale wind measurement; raw structure-level data are not included.",
        ),
        entry(
            "nexrad_level2", "radar observation",
            "NOAA NEXRAD Level II archive on AWS/Unidata",
            "https://registry.opendata.aws/noaa-nexrad/",
            "NEXRAD Level II archive, 1991–present; local sample is one KTLX volume.",
            "Reflectivity, radial velocity, spectrum width, dual-polarization moments, range/azimuth/elevation/time and Nyquist metadata",
            "NEXRAD Archive II / gzip", "data/raw/KTLX20130520_201643_V06.gz", "downloaded_one_volume",
            "NOAA NODD open data; attribution requested; no endorsement may be implied. Modified data must not be called unaltered NOAA data.",
            "Radial velocity is at finite range, pulse volume and beam height. This split-cut volume has different moments in adjacent low sweeps; no dealiasing or tangential-wind conversion is done.",
            "data/raw/KTLX20130520_201643_V06.ar2v; data/curated/ktlx_20130520_201643_low_sweeps.npz; data/curated/ktlx_20130520_201643_gate_sample.csv",
        ),
        entry(
            "aws_nexrad_registry", "source terms / archive registry",
            "NEXRAD on AWS — Registry of Open Data on AWS", "https://registry.opendata.aws/noaa-nexrad/",
            "Registry and usage guidance for the NOAA NEXRAD archive.",
            "Bucket names, public-data access, attribution, and modification/attribution caveats",
            "HTML", "data/raw/aws_nexrad_registry.html", "downloaded",
            "NOAA NODD open data; attribution requested; no endorsement may be implied.",
            "Registry terms apply to downloads and derivatives; modified data must not be described as unaltered NOAA data.",
        ),
        entry(
            "nexrad_ktlx_day_inventory", "radar inventory / size and access",
            "KTLX 2013-05-20 S3 object listing", "https://unidata-nexrad-level2.s3.amazonaws.com/?list-type=2&prefix=2013/05/20/KTLX/",
            "323 objects for KTLX on 2013-05-20; listing downloaded, not all objects.",
            "Object keys and compressed sizes; 2,445,066,817 bytes total (about 2.28 GiB)",
            "S3 XML", "data/raw/unidata_nexrad_ktlx_20130520_list.xml", "inventory_downloaded_not_full_archive",
            "Same open NEXRAD terms as the archive.",
            "The full day is deferred in phase 1; 19–21 UTC alone is about 240.6 MB compressed.",
        ),
        entry(
            "wyoming_oun_1200", "environmental observation",
            "University of Wyoming observed Norman radiosonde, 2013-05-20 12 UTC",
            "https://weather.uwyo.edu/wsgi/sounding?datetime=2013-05-20%2012%3A00%3A00&id=72357&type=TEXT%3ALIST",
            "Station 72357, Norman/Max Westheimer A, Oklahoma; one profile.",
            "Pressure, height, temperature, dewpoint, RH, mixing ratio, wind, theta and reported indices",
            "HTML text profile", "data/raw/wyoming_oun_20130520_1200.html", "downloaded",
            "University of Wyoming archive; cite station, time and source URL.",
            "A point sounding is environmental context, not a complete tornado-scale 3D initial/boundary condition.",
            "data/curated/moore_soundings.csv; data/curated/moore_sounding_indices.csv",
        ),
        entry(
            "wyoming_oun_1800", "environmental observation",
            "University of Wyoming observed Norman radiosonde, 2013-05-20 18 UTC",
            "https://weather.uwyo.edu/wsgi/sounding?datetime=2013-05-20%2018%3A00%3A00&id=72357&type=TEXT%3ALIST",
            "Station 72357, Norman/Max Westheimer A, Oklahoma; one profile.",
            "Pressure, height, temperature, dewpoint, RH, mixing ratio, wind, theta and reported indices",
            "HTML text profile", "data/raw/wyoming_oun_20130520_1800.html", "downloaded",
            "University of Wyoming archive; cite station, time and source URL.",
            "Reported MUCAPE/MUCIN and derived bulk shear are not SPC STP values and not direct tornado winds.",
            "data/curated/moore_soundings.csv; data/curated/moore_sounding_indices.csv",
        ),
        entry(
            "spc_oun_1700", "environmental observation / special sounding",
            "SPC observed radiosonde analysis page, 2013-05-20 17 UTC",
            "https://www.spc.noaa.gov/exper/archive/events/20130520/soundings/13052017_SNDG/",
            "SPC special observed-sounding page with OUN map/image.",
            "OUN skew-T image; tabular OUN.txt was requested but returned HTTP 404",
            "HTML + GIF", "data/raw/spc_soundings.html", "html_and_gif_downloaded__tabular_unavailable",
            "NOAA/SPC source; cite page and image.",
            "The GIF is not used as a numerical sounding dataset; use the downloaded Wyoming text profiles for tabular work.",
            "data/raw/spc_oun_2013052017.gif",
        ),
        entry(
            "spc_stp_scp", "environmental index methodology",
            "SPC STP and SCP sounding help", "https://www.spc.noaa.gov/exper/soundings/help/stp.html",
            "Method definitions for significant tornado and supercell composite parameters.",
            "mlCAPE/sbCAPE, SRH, bulk wind difference, LCL and CINH terms; SCP ingredients",
            "HTML", "data/raw/spc_stp_help.html", "methodology_downloaded_not_event_values",
            "NOAA/SPC documentation; cite source.",
            "Composite environmental indices are not direct tornado-wind measurements and are not computed here as official STP/SCP values.",
            related_urls="https://www.spc.noaa.gov/exper/soundings/help/scp.html",
        ),
        entry(
            "spc_ef_scale", "methodology / damage scale",
            "SPC Enhanced Fujita Scale", "https://www.spc.noaa.gov/efscale/",
            "EF damage-indicator and estimated-wind methodology reference.",
            "EF categories, damage indicators, and damage-based wind estimates",
            "HTML", "data/raw/spc_ef_scale.html", "methodology_downloaded_not_event_values",
            "NOAA/SPC source; cite the specific scale documentation.",
            "EF-scale wind estimates are damage-based and are not radar radial velocity or direct tornado-wind observations.",
        ),
        entry(
            "era5", "reanalysis / environmental context",
            "Copernicus ERA5 hourly single levels", "https://cds.climate.copernicus.eu/datasets/reanalysis-era5-single-levels?tab=overview",
            "Global hourly reanalysis, 1940–present; 0.25° atmospheric grid in the CDS subset.",
            "Atmospheric/surface fields for environmental context",
            "GRIB / CDS API", "", "not_downloaded_account_and_terms_required",
            "Copernicus licence and CDS account/terms apply; not downloaded in this phase.",
            "Reanalysis is not a tornado-scale observation and does not supply a complete storm-scale initial/boundary condition by itself.",
        ),
        entry(
            "nssl_research_radars", "research radar lead",
            "NSSL: Radars capture valuable scans of May 2013 tornadoes",
            "https://inside.nssl.noaa.gov/nsslnews/2013/05/radars-capture-valuable-scans-of-may-2013-tornadoes/",
            "NSSL PAR, KTLX and TDWR research scans for May 19–20, 2013.",
            "Research radar loops and collection context",
            "HTML / image loops", "data/raw/nssl_moore_radar.html", "page_downloaded_raw_research_data_not_acquired",
            "NOAA/NSSL page; raw research-data access and terms must be verified separately.",
            "Images/loops are not the raw PAR/TDWR archive; no raw research-radar download is claimed.",
        ),
        entry(
            "igra", "upper-air archive lead",
            "NOAA Integrated Global Radiosonde Archive", "https://www.ncei.noaa.gov/products/weather-balloon/integrated-global-radiosonde-archive",
            "Global radiosonde and pilot-balloon observations.",
            "Pressure-level and significant-level thermodynamic/wind profiles",
            "Archive files", "", "not_downloaded_station_time_selection_required",
            "NOAA/NCEI source; cite archive and station/time subset.",
            "Requires station and time selection; not yet an event-specific download.",
        ),
        entry(
            "spc_climatology", "climatology lead",
            "SPC gridded tornado climatology", "https://www.spc.noaa.gov/wcm/climo/alltorn.nc",
            "Gridded tornado climatology; related EF1+/EF2+/EF4+ products are linked from SPC WCM.",
            "Gridded climatological frequencies",
            "NetCDF", "", "not_downloaded",
            "NOAA/SPC source; cite dataset.",
            "Climatology is not an event-scale radar or damage observation.",
        ),
    ]
    rows.extend(catalog_sources())
    return rows


def catalog_sources() -> list[dict]:
    """Source entries for the wide SPC/NCEI phase, including raw-file links."""
    rows = [
        entry(
            "spc_actual_combined", "damage_report / wide catalog",
            "SPC 1950–2025 actual tornado tracks", "https://www.spc.noaa.gov/wcm/data/1950-2025_actual_tornadoes.csv",
            "73,458 source-declared single-track rows for 1950–2025.",
            "om, date/time/tz, F/EF, casualties, loss, endpoints, length/width, county FIPS and segment flags",
            "CSV", "data/raw/1950-2025_actual_tornadoes.csv", "downloaded",
            "NOAA/SPC source; read the format specification and changelog.",
            "Actual tracks are not independent NCEI EVENT_IDs; loss units vary by schema and era.",
            "data/raw/1950-2025_all_tornadoes.csv; data/curated/tornado_catalog.csv.gz",
        ),
        entry(
            "spc_raw_segments_combined", "damage_report / raw segments",
            "SPC 1950–2025 all tornado records including segments", "https://www.spc.noaa.gov/wcm/data/1950-2025_all_tornadoes.csv",
            "74,956 raw rows; includes state/county segment representations.",
            "Same SPC fields plus ns/sn/sg segment scope",
            "CSV", "data/raw/1950-2025_all_tornadoes.csv", "downloaded",
            "NOAA/SPC source; keep segment scope explicit.",
            "Rows are not all independent tornadoes; do not sum segments as whole-track events.",
            "data/curated/tornado_segment_catalog.csv.gz",
        ),
        entry(
            "spc_annual_crosschecks", "damage_report / source cross-checks",
            "SPC annual and period tornado CSV files", "https://www.spc.noaa.gov/wcm/",
            "1990–1999, 2005–2008, 2011, 2016, 2020 and inspected 2013 source versions.",
            "Source-specific om, time, track, loss and schema fields",
            "CSV", "data/raw/90-99_torn.csv", "downloaded_crosscheck_versions",
            "NOAA/SPC source; cite the specific annual/period file.",
            "Annual/decade and combined full-dump rows can differ; values are compared, not silently merged.",
            "data/raw/2005-2007_torn.csv; data/raw/2008_torn.csv; data/raw/2011_torn.csv; data/raw/2016_torn.csv; data/raw/2020_torn.csv",
        ),
        entry(
            "spc_changelogs", "methodology / changelog",
            "SPC severe database changelogs", "https://www.spc.noaa.gov/wcm/data/changelog.txt",
            "Loss representation and database revision notes.",
            "Loss-unit statements and data revisions",
            "TXT", "data/raw/spc_changelog.txt", "downloaded",
            "NOAA/SPC source; cite the specific changelog.",
            "The changelog does not make unlike loss fields directly summable.",
            "data/raw/spc_changelog_root.txt",
        ),
    ]
    # NCEI files are the bounded cross-check set acquired by
    # acquire_ncei_catalog.py.  Use the actual local names recorded there.
    acquisition_path = RAW / "ncei_catalog_acquisition.json"
    acquisition = json.loads(acquisition_path.read_text(encoding="utf-8")) if acquisition_path.exists() else {"downloads": []}
    by_key = {(row.get("year"), row.get("kind")): row for row in acquisition.get("downloads", [])}
    rows.append(entry(
        "ncei_catalog_acquisition", "acquisition metadata",
        "NCEI cross-check acquisition manifest", NCEI_BASE,
        "URLs, local paths, sizes, hashes and status for the bounded NCEI cross-check set.",
        "Acquisition provenance only", "JSON", "data/raw/ncei_catalog_acquisition.json",
        "downloaded" if acquisition_path.exists() else "not_acquired",
        "NOAA/NCEI source URLs and local acquisition metadata; cite exact files.",
        "This manifest does not claim a complete NCEI archive download.",
    ))
    for year in ["1999", "2005", "2006", "2007", "2008", "2011", "2013", "2016", "2020"]:
        # The original Moore manifest already contains the 2013 NCEI entries.
        if year == "2013":
            continue
        for kind in ["details", "locations", "fatalities"]:
            record = by_key.get((year, kind), {})
            local = record.get("path", "")
            status = "downloaded" if local and (ROOT / local).exists() else "not_acquired_or_failed"
            rows.append(entry(
                f"ncei_{kind}_{year}", "damage_report / NCEI cross-check",
                f"NCEI Storm Events {kind}, {year}", record.get("url", NCEI_BASE),
                f"Bounded {year} NCEI cross-check source; only Tornado rows are curated.",
                "EVENT_ID segments, county/zone metadata, impacts, damage and coordinates" if kind == "details" else "EVENT_ID-linked aggregate/location rows",
                "CSV.gz", local, status,
                "NOAA/NCEI public source; cite the exact creation-date file.",
                "County/zone segments are not automatically separate tornadoes; candidate SPC links are not a universal crosswalk.",
                f"data/curated/ncei_{kind if kind != 'details' else 'tornado_segments'}.csv" if kind != "details" else "data/curated/ncei_tornado_segments.csv",
            ))
    return rows


def nexrad_inventory() -> dict:
    path = RAW / "unidata_nexrad_ktlx_20130520_list.xml"
    root = ET.parse(path).getroot()
    ns = {"s": "http://s3.amazonaws.com/doc/2006-03-01/"}
    rows = []
    for item in root.findall("s:Contents", ns):
        rows.append({
            "key": item.find("s:Key", ns).text,
            "size_bytes": int(item.find("s:Size", ns).text),
        })
    total = sum(row["size_bytes"] for row in rows)
    return {
        "object_count": len(rows),
        "total_compressed_bytes": total,
        "total_compressed_gib": total / 2**30,
        "listing_sha256": digest(path),
        "note": "Listing only; the full day was not downloaded.",
    }


def raw_file_inventory(source_rows: list[dict]) -> list[dict]:
    """List every raw-directory file, including derivatives and metadata."""
    source_by_path: dict[str, str] = {}
    for row in source_rows:
        for key in ("local_path", "related_local_paths"):
            value = row.get(key, "")
            if value and not value.startswith("http"):
                for item in value.split("; "):
                    if item:
                        source_by_path[item] = row["source_id"]
    result = []
    for path in sorted(RAW.iterdir()):
        if not path.is_file():
            continue
        relative = str(path.relative_to(ROOT))
        if path.suffix == ".ar2v":
            role = "decompressed_derivative"
        elif path.suffix == ".json" and "acquisition" in path.name:
            role = "acquisition_metadata"
        else:
            role = "source_download"
        result.append({
            "path": relative,
            "size_bytes": path.stat().st_size,
            "sha256": digest(path),
            "role": role,
            "source_id": source_by_path.get(relative, ""),
        })
    return result


def main() -> None:
    CURATED.mkdir(parents=True, exist_ok=True)
    rows = sources()
    for row in rows:
        local = row["local_path"]
        path = ROOT / local if local else None
        if path is not None and path.exists():
            row["size_bytes"] = path.stat().st_size
            row["sha256"] = digest(path)
            if row["download_status"] == "reference_only_not_downloaded":
                row["download_status"] = "downloaded"
        else:
            row["size_bytes"] = ""
            row["sha256"] = ""
    fields = [
        "source_id", "category", "title", "url", "coverage", "variables", "format",
        "local_path", "related_local_paths", "related_urls", "download_status", "size_bytes", "sha256",
        "usage_terms", "limitations",
    ]
    with (CURATED / "empirical_inventory.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    raw_rows = raw_file_inventory(rows)
    raw_fields = ["path", "size_bytes", "sha256", "role", "source_id"]
    with (ROOT / "data" / "raw_file_manifest.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=raw_fields)
        writer.writeheader()
        writer.writerows(raw_rows)
    manifest = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "project_root": str(ROOT),
        "source_count": len(rows),
        "sources": rows,
        "raw_file_count": len(raw_rows),
        "raw_files": raw_rows,
        "nexrad_ktlx_2013_05_20_inventory": nexrad_inventory(),
        "notes": [
            "Raw files are preserved separately from curated derivatives.",
            "No ERA5, full-day NEXRAD, raw NSSL PAR/TDWR, or structure-level DAT download is claimed.",
            "SHA-256 values are for local files, not for remote objects unless the same bytes were downloaded.",
        ],
    }
    (ROOT / "data" / "source_manifest.json").write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({"inventory": str(CURATED / "empirical_inventory.csv"), "source_count": len(rows), "raw_file_count": len(raw_rows), "raw_file_manifest": "data/raw_file_manifest.csv", "nexrad": manifest["nexrad_ktlx_2013_05_20_inventory"]}, indent=2))


if __name__ == "__main__":
    main()
