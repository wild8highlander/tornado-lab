#!/usr/bin/env python3
"""Package only this tornado-empirical project into a verified ZIP.

By default the archive is compact enough for the workspace viewer.  Two bulky
added NCEI details downloads are excluded from the ZIP only; they remain in the
workspace and their URLs/hashes are recorded in ARCHIVE_MANIFEST.json.  Use
--full to include every project file (the result may exceed the viewer limit).
Other workspace projects are never traversed.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import zipfile
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT.parent / "tornado-empirical.zip"
MANIFEST = ROOT / "ARCHIVE_MANIFEST.json"
DEFAULT_EXCLUSIONS = [
    "data/raw/StormEvents_details-ftp_v1.0_d2008_c20260323.csv.gz",
    "data/raw/StormEvents_details-ftp_v1.0_d2011_c20260323.csv.gz",
]
EXCLUDED_DIRS = {
    ".git", ".arena", ".cache", ".local", ".mypy_cache", ".next", ".nox", ".npm",
    ".nuxt", ".output", ".parcel-cache", ".playwright-cli", ".pytest_cache", ".ruff_cache",
    ".svelte-kit", ".tox", ".turbo", ".venv", ".vite", "__pycache__", "build", "coverage",
    "dist", "node_modules", "out", "target",
}


def digest(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def included(path: Path) -> bool:
    relative = path.relative_to(ROOT)
    if any(part in EXCLUDED_DIRS for part in relative.parts):
        return False
    if path.is_symlink() or not path.is_file():
        return False
    if path == MANIFEST or path.suffix in {".pyc", ".part", ".zip"}:
        return False
    return True


def source_urls() -> dict[str, str]:
    """Recover source URLs for omitted raw files without inventing provenance."""
    urls: dict[str, str] = {}
    acquisition = ROOT / "data" / "raw" / "ncei_catalog_acquisition.json"
    if acquisition.exists():
        for row in json.loads(acquisition.read_text(encoding="utf-8")).get("downloads", []):
            if row.get("path") and row.get("url"):
                urls[row["path"]] = row["url"]
    source_manifest = ROOT / "data" / "source_manifest.json"
    if source_manifest.exists():
        for source in json.loads(source_manifest.read_text(encoding="utf-8")).get("sources", []):
            for key in ("local_path", "related_local_paths"):
                value = source.get(key, "")
                if value and not value.startswith("http"):
                    for item in value.split("; "):
                        if item:
                            urls.setdefault(item, source.get("url", ""))
    return urls


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--full", action="store_true", help="include all project files, possibly exceeding the viewer limit")
    parser.add_argument("--exclude", default=",".join(DEFAULT_EXCLUSIONS), help="comma-separated workspace-relative paths to omit from the ZIP only")
    args = parser.parse_args()
    exclusions = [] if args.full else [item.strip() for item in args.exclude.split(",") if item.strip()]
    excluded_paths = set()
    for relative in exclusions:
        path = ROOT / relative
        try:
            path.relative_to(ROOT)
        except ValueError as exc:
            raise ValueError(f"Exclusion must be beneath {ROOT}: {relative}") from exc
        if not path.is_file():
            raise FileNotFoundError(f"Excluded file is not present in the workspace: {path}")
        excluded_paths.add(path)

    files = sorted(
        (path for path in ROOT.rglob("*") if included(path) and path not in excluded_paths),
        key=lambda p: str(p.relative_to(ROOT)),
    )
    urls = source_urls()
    omitted = []
    for path in sorted(excluded_paths, key=lambda p: str(p.relative_to(ROOT))):
        relative = str(path.relative_to(ROOT))
        omitted.append({
            "path": relative,
            "size_bytes": path.stat().st_size,
            "sha256": digest(path),
            "source_url": urls.get(relative, ""),
            "status": "retained_in_workspace_excluded_from_zip_only",
            "reason": "Compact downloadable archive; reacquire with scripts/acquire_ncei_catalog.py if needed",
        })
    manifest = {
        "project": "tornado-empirical",
        "archive_scope": "Only files beneath /home/user/tornado-empirical; no other projects",
        "archive_mode": "full" if args.full else "compact_viewer_limit",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "file_count_excluding_this_manifest": len(files),
        "exclusions": sorted(EXCLUDED_DIRS),
        "omitted_files": omitted,
        "files": [
            {"path": str(path.relative_to(ROOT)), "size_bytes": path.stat().st_size, "sha256": digest(path)}
            for path in files
        ],
        "notes": [
            "Omitted raw files remain in the full workspace and are listed with their original hashes and source URLs above.",
            "For 2008/2011 NCEI details, reacquire with: python scripts/acquire_ncei_catalog.py --years 2008,2011 --kinds details",
            "The archive manifest describes ZIP entries, not a claim that omitted files were deleted from the workspace.",
        ],
    }
    MANIFEST.write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    archive_files = files + [MANIFEST]
    temporary = OUTPUT.with_name(OUTPUT.name + ".part")
    temporary.unlink(missing_ok=True)
    try:
        with zipfile.ZipFile(temporary, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as archive:
            for path in archive_files:
                archive.write(path, arcname=f"tornado-empirical/{path.relative_to(ROOT).as_posix()}")
        with zipfile.ZipFile(temporary) as archive:
            bad = archive.testzip()
            if bad is not None:
                raise RuntimeError(f"ZIP CRC verification failed: {bad}")
            names = archive.namelist()
            if any("__pycache__" in name or name.endswith(".pyc") for name in names):
                raise RuntimeError("Archive contains bytecode/cache files")
            if any("tornado-lab/" in name or "phi-gyre-research-bundle/" in name for name in names):
                raise RuntimeError("Archive contains an excluded project")
            for item in manifest["files"]:
                name = f"tornado-empirical/{item['path']}"
                if name not in names:
                    raise RuntimeError(f"Manifest entry missing from ZIP: {name}")
                if hashlib.sha256(archive.read(name)).hexdigest() != item["sha256"]:
                    raise RuntimeError(f"Manifest hash mismatch: {name}")
            for item in omitted:
                if f"tornado-empirical/{item['path']}" in names:
                    raise RuntimeError(f"Omitted file unexpectedly present: {item['path']}")
        temporary.replace(OUTPUT)
    finally:
        temporary.unlink(missing_ok=True)
    result = {
        "archive": str(OUTPUT), "bytes": OUTPUT.stat().st_size, "sha256": digest(OUTPUT),
        "entries": len(archive_files), "crc_verified": True,
        "omitted_from_zip": [item["path"] for item in omitted],
        "scope": "tornado-empirical only; other projects excluded",
    }
    print(json.dumps(result, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
