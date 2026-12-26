#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Pack the repository into one distributable ZIP (no push, no .git).

    python3 tools/pack_zip.py [--out dist]

Creates ``dist/tornado_master_equation_united.zip`` containing the whole
repository minus the noise (``.git``, ``results/``, ``out/``, caches,
``.tor_lab_settings.json``, the ``dist/`` of this very pack) and writes a
``SHA256SUMS.txt`` of every packed file inside the archive, so the ZIP can be
audited after unpacking with ``sha256sum -c SHA256SUMS.txt``.
"""
from __future__ import annotations

import argparse
import hashlib
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
EXCLUDE_DIRS = {".git", "results", "out", "dist", "__pycache__",
                ".pytest_cache", ".mypy_cache", ".ruff_cache"}
EXCLUDE_NAMES = {".tor_lab_settings.json", ".DS_Store", "SHA256SUMS.txt"}


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def collect_files() -> list:
    out = []
    for p in sorted(ROOT.rglob("*")):
        if p.is_dir():
            continue
        rel = p.relative_to(ROOT)
        parts = set(rel.parts)
        if parts & EXCLUDE_DIRS:
            continue
        if p.name in EXCLUDE_NAMES or p.suffix in (".pyc", ".pyo"):
            continue
        out.append(p)
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(ROOT / "dist"))
    args = ap.parse_args()
    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    zip_path = out_dir / "tornado_master_equation_united.zip"

    files = collect_files()
    with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as z:
        for p in files:
            z.write(p, "tornado_master_equation_united" / p.relative_to(ROOT))
        # checksum manifest: written INSIDE the repo folder with paths relative
        # to it, so `cd tornado_master_equation_united && sha256sum -c SHA256SUMS.txt`
        # works right after unpacking
        lines = []
        for p in files:
            digest = sha256_bytes(p.read_bytes())
            lines.append(f"{digest}  {p.relative_to(ROOT).as_posix()}")
        z.writestr("tornado_master_equation_united/SHA256SUMS.txt",
                   "\n".join(lines) + "\n")

    size_mb = zip_path.stat().st_size / 1e6
    print(f"pack OK: {zip_path} ({size_mb:.2f} MB, {len(files)} files + SHA256SUMS.txt)")
    print(f"zip sha256: {sha256_bytes(zip_path.read_bytes())}")


if __name__ == "__main__":
    main()
