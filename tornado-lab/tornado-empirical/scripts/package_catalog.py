#!/usr/bin/env python3
"""Package only this tornado-empirical project into a verified ZIP.

The archive is written beside the project as ../tornado-empirical.zip.  Other
workspace projects are never traversed.  Caches, bytecode, partial downloads,
and nested ZIPs are excluded.
"""
from __future__ import annotations

import hashlib
import json
import zipfile
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT.parent / "tornado-empirical.zip"
MANIFEST = ROOT / "ARCHIVE_MANIFEST.json"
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


def main() -> None:
    files = sorted((path for path in ROOT.rglob("*") if included(path)), key=lambda p: str(p.relative_to(ROOT)))
    manifest = {
        "project": "tornado-empirical",
        "archive_scope": "Only files beneath /home/user/tornado-empirical; no other projects",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "file_count_excluding_this_manifest": len(files),
        "exclusions": sorted(EXCLUDED_DIRS),
        "files": [
            {"path": str(path.relative_to(ROOT)), "size_bytes": path.stat().st_size, "sha256": digest(path)}
            for path in files
        ],
    }
    MANIFEST.write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    archive_files = files + [MANIFEST]
    with zipfile.ZipFile(OUTPUT, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as archive:
        for path in archive_files:
            archive.write(path, arcname=f"tornado-empirical/{path.relative_to(ROOT).as_posix()}")
    with zipfile.ZipFile(OUTPUT) as archive:
        bad = archive.testzip()
        names = archive.namelist()
        if bad is not None:
            raise RuntimeError(f"ZIP CRC verification failed: {bad}")
        if any(name.startswith(("tornado-lab/", "phi-gyre-research-bundle/")) for name in names):
            raise RuntimeError("Archive contains an excluded project")
        if any("__pycache__" in name or name.endswith(".pyc") for name in names):
            raise RuntimeError("Archive contains bytecode/cache files")
    result = {
        "archive": str(OUTPUT), "bytes": OUTPUT.stat().st_size, "sha256": digest(OUTPUT),
        "entries": len(names), "crc_verified": True,
        "scope": "tornado-empirical only; other projects excluded",
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
