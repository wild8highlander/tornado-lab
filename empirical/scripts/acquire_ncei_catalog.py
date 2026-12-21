#!/usr/bin/env python3
"""Acquire bounded NCEI Storm Events files for SPC cross-check years.

The full SPC catalog is already local.  NCEI is acquired for the years covered
by the downloaded SPC annual/period cross-checks, rather than silently claiming
a complete 1950–2025 NCEI reconciliation.  Files are downloaded atomically with
a 64 MB per-file guard and hashed.  Existing files are never overwritten.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import urllib.error
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

from bs4 import BeautifulSoup

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
INDEX = RAW / "ncei_csv_index.html"
BASE = "https://www.ncei.noaa.gov/pub/data/swdi/stormevents/csvfiles/"
YEARS = ["1999", "2005", "2006", "2007", "2008", "2011", "2013", "2016", "2020"]
KINDS = ["details", "locations", "fatalities"]
MAX_BYTES = 64 * 1024 * 1024


def digest(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def index_links() -> dict[str, list[str]]:
    soup = BeautifulSoup(INDEX.read_text(encoding="utf-8", errors="replace"), "html.parser")
    result: dict[str, list[str]] = {kind: [] for kind in KINDS}
    for anchor in soup.find_all("a", href=True):
        name = anchor["href"]
        for kind in KINDS:
            if f"StormEvents_{kind}-" in name:
                result[kind].append(name)
    return result


def choose_name(links: list[str], year: str, kind: str) -> str:
    candidates = [name for name in links if re.search(rf"_d{year}_", name)]
    if not candidates:
        raise FileNotFoundError(f"No {kind} link for {year} in {INDEX}")
    # Use the same creation snapshot as the existing 2013 Moore curation where
    # available.  This keeps cross-year comparisons tied to recorded sources,
    # not to silently changing remote revisions.
    preferred_date = "c20260707" if kind == "locations" else "c20260323"
    for name in candidates:
        if preferred_date in name:
            return name
    return sorted(candidates)[0]


def download(url: str, path: Path) -> dict:
    if path.exists():
        return {"url": url, "path": str(path.relative_to(ROOT)), "status": "existing",
                "bytes": path.stat().st_size, "sha256": digest(path), "hash_verified": True}
    part = path.with_suffix(path.suffix + ".part")
    if part.exists():
        part.unlink()
    request = urllib.request.Request(url, headers={"User-Agent": "tornado-empirical-curation/1.0"})
    h = hashlib.sha256()
    size = 0
    try:
        with urllib.request.urlopen(request, timeout=90) as response, part.open("wb") as out:
            while True:
                block = response.read(1024 * 1024)
                if not block:
                    break
                size += len(block)
                if size > MAX_BYTES:
                    raise RuntimeError(f"Refusing file larger than {MAX_BYTES} bytes: {url}")
                h.update(block)
                out.write(block)
        part.replace(path)
    except Exception:
        part.unlink(missing_ok=True)
        raise
    return {"url": url, "path": str(path.relative_to(ROOT)), "status": "downloaded",
            "bytes": size, "sha256": h.hexdigest(), "hash_verified": True}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--years", default=",".join(YEARS))
    parser.add_argument("--kinds", default=",".join(KINDS))
    args = parser.parse_args()
    years = [x.strip() for x in args.years.split(",") if x.strip()]
    kinds = [x.strip() for x in args.kinds.split(",") if x.strip()]
    if any(year not in YEARS for year in years) or any(kind not in KINDS for kind in kinds):
        parser.error(f"Choose years from {YEARS} and kinds from {KINDS}")
    links = index_links()
    records = []
    for year in years:
        for kind in kinds:
            name = choose_name(links[kind], year, kind)
            url = BASE + name
            path = RAW / name
            try:
                record = download(url, path)
                record.update({"year": year, "kind": kind, "source_id": f"ncei_{kind}_{year}"})
                print(json.dumps(record), flush=True)
                records.append(record)
            except Exception as exc:
                record = {"url": url, "path": str(path.relative_to(ROOT)), "status": "failed",
                          "error": f"{type(exc).__name__}: {exc}", "year": year, "kind": kind,
                          "source_id": f"ncei_{kind}_{year}"}
                print(json.dumps(record), flush=True)
                records.append(record)
    manifest_path = RAW / "ncei_catalog_acquisition.json"
    old = {"downloads": []}
    if manifest_path.exists():
        try:
            old = json.loads(manifest_path.read_text(encoding="utf-8"))
        except (json.JSONDecodeError, OSError):
            pass
    by_key = {(row.get("year"), row.get("kind")): row for row in old.get("downloads", [])}
    by_key.update({(row["year"], row["kind"]): row for row in records})
    manifest = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "scope": "NCEI cross-check years only; not a complete 1950–2025 NCEI archive",
        "years": YEARS, "kinds": KINDS, "max_bytes_per_file": MAX_BYTES,
        "index_path": "data/raw/ncei_csv_index.html",
        "downloads": [by_key[key] for key in sorted(by_key, key=lambda x: (x[0] or "", x[1] or ""))],
        "full_archive_download_performed": False,
    }
    manifest_path.write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({"manifest": str(manifest_path), "records": len(records),
                      "failed": sum(row["status"] == "failed" for row in records)}, indent=2))


if __name__ == "__main__":
    main()
