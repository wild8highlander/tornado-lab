# ARCHIVED SNAPSHOT (2026-12-21): packaging script of the original
# phi-gyre-research-bundle.zip, preserved for provenance. Paths below point to
# the original workspace layout; they are intentionally left as historical
# record. The bundle itself is unpacked in this repository (see README.archive.md).

#!/usr/bin/env python3
"""Build the user-scoped laboratory + independent-research ZIP.

The new scope intentionally has no upstream staging tree and no monograph
materials.  An explicit allowlist is used for local research/lab files, followed
by a second forbidden-path check on every file that is about to be archived.
"""
from __future__ import annotations

import hashlib
import json
import shutil
import zipfile
from pathlib import Path
from typing import Iterable, Tuple

ROOT = Path(__file__).resolve().parent
PACKAGE_PARENT = ROOT / "package"
PACKAGE = PACKAGE_PARENT / "phi-gyre-research-bundle"
ZIP_PATH = ROOT / "phi-gyre-research-bundle.zip"
REPORT_PATH = ROOT / "archive_report.json"

FORBIDDEN_SUFFIXES = {".doc", ".docx", ".pdf", ".tex"}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def copy_file(source: Path, destination: Path) -> None:
    if not source.is_file():
        raise FileNotFoundError(source)
    destination.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(source, destination)


def forbidden_path(relative: str) -> bool:
    """Return True for paths excluded by the new user scope."""
    path = Path(relative)
    parts = [part.lower() for part in path.parts]
    if not parts or parts[0] == "source":
        return True
    if any("monograph" in part for part in parts):
        return True
    if path.suffix.lower() in FORBIDDEN_SUFFIXES:
        return True
    # Also catch a monograph document with an unusual directory/name casing.
    return "phi_monograph" in path.name.lower() or "monograph" in path.name.lower()


def lab_root() -> Path:
    # Original workspace layout: bundle and tornado-lab are siblings.  The
    # fallback also makes the packager usable from a future extracted layout.
    local = ROOT / "tornado-lab"
    return local if local.is_dir() else ROOT.parent / "tornado-lab"


def local_files() -> Iterable[Tuple[Path, str]]:
    """Yield only explicitly scoped local research and lab payload files."""
    for name in ("phi_model.py", "run_audit.py", "test_phi_model.py", "RESEARCH_REPORT.md"):
        yield ROOT / "research" / name, f"research/{name}"
    results = ROOT / "research" / "results"
    if results.is_dir():
        for path in sorted(results.iterdir()):
            if path.is_file() and path.suffix.lower() in {".json", ".csv", ".log", ".txt"}:
                yield path, f"research/results/{path.name}"

    lab = lab_root()
    if not lab.is_dir():
        raise FileNotFoundError(f"laboratory directory not found: {lab}")
    for path in sorted(lab.rglob("*")):
        if not path.is_file():
            continue
        relative = path.relative_to(lab)
        if "__pycache__" in relative.parts or path.suffix.lower() in {".pyc", ".pyo"}:
            continue
        if relative.parts[0] == "data":
            # Keep the data README and the curated validation artifacts only.
            # Generated experiment runs and scratch validation_test are excluded.
            keep = relative.as_posix() == "data/README.md" or (
                len(relative.parts) > 1 and relative.parts[1] == "validation"
            )
            if not keep:
                continue
        archive_relative = f"tornado-lab/{relative.as_posix()}"
        if forbidden_path(archive_relative):
            raise RuntimeError(f"forbidden lab path selected: {archive_relative}")
        yield path, archive_relative


def main() -> None:
    if PACKAGE_PARENT.exists():
        shutil.rmtree(PACKAGE_PARENT)
    PACKAGE.mkdir(parents=True)
    archive_readme = ROOT / "README.archive.md"
    if not archive_readme.is_file():
        archive_readme = ROOT / "README.md"
    copy_file(archive_readme, PACKAGE / "README.md")

    for source, archive_relative in local_files():
        if forbidden_path(archive_relative):
            raise RuntimeError(f"forbidden payload path selected: {archive_relative}")
        copy_file(source, PACKAGE / archive_relative)

    payload = sorted(
        (p for p in PACKAGE.rglob("*") if p.is_file() and p.name not in {"MANIFEST.json", "SHA256SUMS.txt"}),
        key=lambda p: p.relative_to(PACKAGE).as_posix(),
    )
    files = []
    for path in payload:
        relative = path.relative_to(PACKAGE).as_posix()
        if forbidden_path(relative):
            raise RuntimeError(f"forbidden payload path in package: {relative}")
        files.append({
            "path": relative,
            "bytes": path.stat().st_size,
            "sha256": sha256(path),
            "origin": (
                "local_research" if relative.startswith("research/")
                else "local_lab" if relative.startswith("tornado-lab/")
                else "archive_readme"
            ),
        })

    manifest = {
        "schema": "phi-gyre-research-bundle-v2",
        "created_date": "2026-12-21",
        "scope": (
            "local independent research + tornado-lab + curated validation artifacts only; "
            "no upstream staging, no monograph directories, no phi DOCX/PDF/LaTeX"
        ),
        "excluded_scope": [
            "source/ and all staged upstream files",
            "all monograph/ directories and monograph text extracts",
            "phi DOCX/PDF/LaTeX materials",
            "full_repo and unrelated staged files",
            "generated caches, scratch validation_test and experiment outputs outside data/validation",
        ],
        "validation_status": (
            "point-vortex reproducibility + numerical analytical validation only; "
            "no DNS/tornado validation"
        ),
        "file_count": len(files),
        "total_bytes": sum(item["bytes"] for item in files),
        "files": files,
    }
    (PACKAGE / "MANIFEST.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    checksum_files = payload + [PACKAGE / "MANIFEST.json"]
    (PACKAGE / "SHA256SUMS.txt").write_text(
        "".join(
            f"{sha256(path)}  {path.relative_to(PACKAGE).as_posix()}\n"
            for path in checksum_files
        ),
        encoding="utf-8",
    )

    if ZIP_PATH.exists():
        ZIP_PATH.unlink()
    with zipfile.ZipFile(ZIP_PATH, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as archive:
        for path in sorted(PACKAGE.rglob("*")):
            if path.is_file():
                archive.write(path, arcname=f"{PACKAGE.name}/{path.relative_to(PACKAGE).as_posix()}")

    # Verify CRC, exact file list, payload hashes, and the new scope again from
    # the ZIP itself rather than trusting the staging directory.
    with zipfile.ZipFile(ZIP_PATH) as archive:
        bad_crc = archive.testzip()
        if bad_crc is not None:
            raise RuntimeError(f"ZIP CRC failure: {bad_crc}")
        names = {name for name in archive.namelist() if not name.endswith("/")}
        expected = {f"{PACKAGE.name}/{item['path']}" for item in files}
        expected.update({f"{PACKAGE.name}/MANIFEST.json", f"{PACKAGE.name}/SHA256SUMS.txt"})
        if names != expected:
            raise RuntimeError(f"ZIP file list mismatch: missing={expected-names}, extra={names-expected}")
        for name in names:
            relative = name.split("/", 1)[1]
            if forbidden_path(relative):
                raise RuntimeError(f"forbidden ZIP entry: {name}")
        for item in files:
            data = archive.read(f"{PACKAGE.name}/{item['path']}")
            if hashlib.sha256(data).hexdigest() != item["sha256"]:
                raise RuntimeError(f"ZIP hash mismatch: {item['path']}")

    report = {
        "zip": str(ZIP_PATH),
        "zip_bytes": ZIP_PATH.stat().st_size,
        "zip_sha256": sha256(ZIP_PATH),
        "payload_file_count": len(files) + 2,
        "payload_uncompressed_bytes": manifest["total_bytes"] + (PACKAGE / "MANIFEST.json").stat().st_size + (PACKAGE / "SHA256SUMS.txt").stat().st_size,
        "zip_crc_verified": True,
        "payload_hashes_verified": True,
        "forbidden_scope_verified": True,
        "upstream_staging_included": False,
        "scope": manifest["scope"],
    }
    REPORT_PATH.write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
