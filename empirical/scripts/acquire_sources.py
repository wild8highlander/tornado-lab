#!/usr/bin/env python3
"""Reproduce the phase-1 source downloads without credentials.

Default behavior downloads the small Moore sample and one NEXRAD volume.  It
never downloads the full KTLX day (the saved listing shows about 2.28 GiB of
compressed objects).  Use --inventory-only to refresh just the S3 listing.
Existing files are retained unless --force is supplied.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import shutil
import sys
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from pathlib import Path
from urllib.error import HTTPError
from urllib.parse import urlencode
from urllib.request import Request, urlopen

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
NEXRAD_PREFIX = "2013/05/20/KTLX/"
NEXRAD_BUCKET = "https://unidata-nexrad-level2.s3.amazonaws.com/"
NEXRAD_NAME = "KTLX20130520_201643_V06.gz"
NEXRAD_URL = NEXRAD_BUCKET + NEXRAD_PREFIX + NEXRAD_NAME
NCEI_BASE = "https://www.ncei.noaa.gov/pub/data/swdi/stormevents/csvfiles/"


def wyoming(hour: int) -> str:
    query = urlencode({"datetime": f"2013-05-20 {hour:02d}:00:00", "id": "72357", "type": "TEXT:LIST"})
    return "https://weather.uwyo.edu/wsgi/sounding?" + query


def sample_sources() -> list[dict]:
    return [
        {"url": "https://www.spc.noaa.gov/wcm/data/2013_torn.csv", "path": "spc_2013_torn.csv", "sha256": "95af28188494223ac5314c3b6249685c128c34f1c426d4a2af346e37f898ff9f"},
        {"url": "https://www.spc.noaa.gov/wcm/data/SPC_severe_database_description.pdf", "path": "SPC_severe_database_description.pdf", "sha256": "426bd3abc0aa12ff3a7f63f8fdd326d71448119b188f3da8f95b39578fa9779a"},
        {"url": NCEI_BASE + "StormEvents_details-ftp_v1.0_d2013_c20260323.csv.gz", "path": "StormEvents_details-ftp_v1.0_d2013_c20260323.csv.gz", "sha256": "4fa4036ed1c7ea9a779d5a5841d18de08596c423920189a9e6173488d1a98260"},
        {"url": NCEI_BASE + "StormEvents_locations-ftp_v1.0_d2013_c20260707.csv.gz", "path": "StormEvents_locations-ftp_v1.0_d2013_c20260707.csv.gz", "sha256": "22d23e75d46a388abbe41c860813dd35467da0a61f7627e34b56b1075cdbb2ad"},
        {"url": NCEI_BASE + "StormEvents_fatalities-ftp_v1.0_d2013_c20260323.csv.gz", "path": "StormEvents_fatalities-ftp_v1.0_d2013_c20260323.csv.gz", "sha256": "848af3d957c282b98cc7118745c894f526fe7235ff5814de9933c264da97eec8"},
        {"url": "https://www.weather.gov/oun/events-20130520", "path": "nws_moore.html"},
        {"url": "https://www.weather.gov/media/publications/assessments/13oklahoma_tornadoes.pdf", "path": "nws_assessment.pdf", "sha256": "a43a5c3a240418c9691b5966b47815d4171846a0a5243d9f76692ff608328087"},
        {"url": "https://www.weather.gov/media/oun/stormdata/oun201305.pdf", "path": "nws_stormdata.pdf", "sha256": "aca841adb4f781fc7ebd232f88bbca6f37e2c36fe9051bc603f81f565078f223"},
        {"url": wyoming(12), "path": "wyoming_oun_20130520_1200.html", "sha256": "b3f9eee1610f425de2b19ba4ae264875281111feb576d9ba26b945d9a8cfcc07"},
        {"url": wyoming(18), "path": "wyoming_oun_20130520_1800.html", "sha256": "ce57c64c54608e1dba3368edc6680c0ab6a0ba52fa9a4a680a84957d5985c108"},
        {"url": "https://www.spc.noaa.gov/exper/archive/events/20130520/soundings/13052017_SNDG/", "path": "spc_soundings.html"},
        {"url": "https://www.spc.noaa.gov/exper/archive/events/20130520/soundings/13052017_SNDG/OUN.gif", "path": "spc_oun_2013052017.gif", "sha256": "6953fe8037f70cd3640a6639843e3950b5b766ed9ded67e03d7cdcd9e2d425dd"},
        {"url": NEXRAD_URL, "path": NEXRAD_NAME, "sha256": "772e01b154a5c966982a6d0aa2fc78bc64f08a9b77165b74dc02d7aa5aa69275"},
        {"url": "https://www.spc.noaa.gov/wcm/", "path": "spc_wcm.html"},
        {"url": "https://www.spc.noaa.gov/exper/soundings/help/stp.html", "path": "spc_stp_help.html"},
        {"url": "https://www.spc.noaa.gov/efscale/", "path": "spc_ef_scale.html"},
        {"url": "https://inside.nssl.noaa.gov/nsslnews/2013/05/radars-capture-valuable-scans-of-may-2013-tornadoes/", "path": "nssl_moore_radar.html"},
        {"url": "https://registry.opendata.aws/noaa-nexrad/", "path": "aws_nexrad_registry.html"},
        {"url": NCEI_BASE, "path": "ncei_csv_index.html"},
    ]


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def download(item: dict, force: bool = False, max_bytes: int = 64 * 1024 * 1024) -> dict:
    destination = RAW / item["path"]
    result = {"url": item["url"], "path": str(destination.relative_to(ROOT)), "status": "existing"}
    if destination.exists() and not force:
        result.update({"bytes": destination.stat().st_size, "sha256": sha256(destination)})
    else:
        destination.parent.mkdir(parents=True, exist_ok=True)
        temporary = destination.with_suffix(destination.suffix + ".part")
        request = Request(item["url"], headers={"User-Agent": "Mozilla/5.0 (research data acquisition)"})
        try:
            with urlopen(request, timeout=120) as response, temporary.open("wb") as output:
                length = response.headers.get("Content-Length")
                if length and int(length) > max_bytes:
                    raise RuntimeError(f"refusing download larger than {max_bytes} bytes: {item['url']}")
                total = 0
                while True:
                    block = response.read(1024 * 1024)
                    if not block:
                        break
                    total += len(block)
                    if total > max_bytes:
                        raise RuntimeError(f"download exceeded {max_bytes} bytes: {item['url']}")
                    output.write(block)
            temporary.replace(destination)
        except Exception:
            temporary.unlink(missing_ok=True)
            raise
        result["status"] = "downloaded"
        result.update({"bytes": destination.stat().st_size, "sha256": sha256(destination)})
    expected = item.get("sha256")
    if expected and result.get("sha256") != expected:
        result["status"] = "hash_mismatch"
        result["expected_sha256"] = expected
    else:
        result["hash_verified"] = bool(expected)
    return result


def inventory_listing(force: bool = False) -> dict:
    destination = RAW / "unidata_nexrad_ktlx_20130520_list.xml"
    url = NEXRAD_BUCKET + "?" + urlencode({"list-type": "2", "prefix": NEXRAD_PREFIX})
    if not destination.exists() or force:
        request = Request(url, headers={"User-Agent": "Mozilla/5.0 (research data acquisition)"})
        with urlopen(request, timeout=120) as response:
            data = response.read()
        if len(data) > 16 * 1024 * 1024:
            raise RuntimeError("unexpectedly large S3 listing")
        destination.write_bytes(data)
    root = ET.parse(destination).getroot()
    ns = {"s": "http://s3.amazonaws.com/doc/2006-03-01/"}
    sizes = [int(item.find("s:Size", ns).text) for item in root.findall("s:Contents", ns)]
    summary = {
        "url": url,
        "listing_path": str(destination.relative_to(ROOT)),
        "listing_sha256": sha256(destination),
        "object_count": len(sizes),
        "total_compressed_bytes": sum(sizes),
        "total_compressed_gib": sum(sizes) / 2**30,
        "downloaded": False,
        "note": "Inventory only; no full-day radar objects were downloaded.",
    }
    (ROOT / "data" / "nexrad_inventory_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


def decompress_radar(force: bool = False) -> dict:
    source = RAW / NEXRAD_NAME
    destination = RAW / NEXRAD_NAME.replace(".gz", ".ar2v")
    if destination.exists() and not force:
        return {"path": str(destination.relative_to(ROOT)), "status": "existing", "bytes": destination.stat().st_size, "sha256": sha256(destination)}
    with gzip.open(source, "rb") as input_file, destination.open("wb") as output:
        shutil.copyfileobj(input_file, output)
    with destination.open("rb") as f:
        header = f.read(12)
    if not header.startswith(b"AR2V"):
        destination.unlink(missing_ok=True)
        raise RuntimeError("decompressed radar does not have an AR2V header")
    return {"path": str(destination.relative_to(ROOT)), "status": "decompressed", "bytes": destination.stat().st_size, "sha256": sha256(destination)}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inventory-only", action="store_true")
    parser.add_argument("--force", action="store_true")
    parser.add_argument("--skip-radar-decompress", action="store_true")
    args = parser.parse_args()
    RAW.mkdir(parents=True, exist_ok=True)
    if args.inventory_only:
        print(json.dumps(inventory_listing(args.force), indent=2))
        return
    results = []
    for item in sample_sources():
        try:
            results.append(download(item, args.force))
        except HTTPError as exc:
            results.append({"url": item["url"], "path": item["path"], "status": f"http_{exc.code}"})
    inventory = inventory_listing(args.force)
    radar_derivative = None if args.skip_radar_decompress else decompress_radar(args.force)
    # The legacy SPC tabular link is optional and currently returns 404.  Keep
    # that fact visible instead of silently treating the GIF as tabular data.
    optional_url = "https://www.spc.noaa.gov/exper/archive/events/20130520/soundings/13052017_SNDG/OUN.txt"
    try:
        with urlopen(Request(optional_url, headers={"User-Agent": "Mozilla/5.0"}), timeout=30) as response:
            optional_status = {"url": optional_url, "status": response.status}
    except HTTPError as exc:
        optional_status = {"url": optional_url, "status": f"http_{exc.code}"}
    manifest = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "downloads": results,
        "radar_decompressed_derivative": radar_derivative,
        "nexrad_inventory": inventory,
        "optional_spc_tabular_sounding": optional_status,
        "full_day_download_performed": False,
    }
    (RAW / "acquisition_manifest.json").write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    failures = [row for row in results if row["status"] in {"hash_mismatch"} or row["status"].startswith("http_")]
    print(json.dumps({"downloaded_or_existing": len(results), "failures": failures, "radar_derivative": radar_derivative, "inventory": inventory}, indent=2))
    if failures:
        sys.exit(2)


if __name__ == "__main__":
    main()
