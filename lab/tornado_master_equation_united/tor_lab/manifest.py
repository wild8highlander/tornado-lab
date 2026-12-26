# -*- coding: utf-8 -*-
"""Provenance manifest of a Tor - LAB run.

``manifest.json`` records everything needed to reproduce and verify a run:
tool versions, python, platform, the config hash, the run seed, per-file
sizes and SHA-256 digests. ``SHA256SUMS.txt`` is the classic coreutils-style
checksum listing so the results folder can be verified with one command
(``sha256sum -c SHA256SUMS.txt``).

~RU~
Манифест провенанса прогона Tor - LAB. ``manifest.json`` записывает всё,
нужное для воспроизведения и проверки прогона: версии инструментов,
python, платформу, хеш конфига, seed прогона, размеры и SHA-256 каждого
файла. ``SHA256SUMS.txt`` -- классический coreutils-список контрольных
сумм, чтобы папку результатов можно было проверить одной командой
(``sha256sum -c SHA256SUMS.txt``).
"""
from __future__ import annotations

import hashlib
import json
import platform
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional


def sha256_file(path: Path, *, chunk: int = 1 << 20) -> str:
    """Streaming SHA-256 of a file (hex digest).

    ~RU~
    Потоковый SHA-256 файла (hex-дайджест).
    """
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while True:
            block = fh.read(chunk)
            if not block:
                break
            h.update(block)
    return h.hexdigest()


def sha256_text(text: str) -> str:
    """SHA-256 of a text blob (utf-8), used for the config fingerprint.

    ~RU~
    SHA-256 текстового блоба (utf-8); используется для отпечатка конфига.
    """
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def build_manifest(*, run_dir: Path, summary: Dict[str, Any], seed: int,
                   tor_lab_version: str, config_name: str,
                   config_fingerprint: str = "",
                   extra: Optional[Dict[str, Any]] = None) -> Dict[str, Any]:
    """Collect the provenance of one run (files must already exist).

    Every file of the run folder except the manifest itself and
    SHA256SUMS.txt is listed with its size and SHA-256 digest; ``extra``
    is merged on top.

    ~RU~
    Собрать провенанс одного прогона (файлы должны уже существовать).
    Каждый файл папки прогона, кроме самого манифеста и SHA256SUMS.txt,
    перечисляется с размером и SHA-256; ``extra`` добавляется поверх.
    """
    files: List[Dict[str, Any]] = []
    run_dir = Path(run_dir)
    for f in sorted(run_dir.rglob("*")):
        if not f.is_file():
            continue
        rel = f.relative_to(run_dir).as_posix()
        if rel == "manifest.json" or rel == "SHA256SUMS.txt":
            continue
        try:
            digest = sha256_file(f)
        except OSError:
            digest = ""
        files.append({"path": rel, "size": f.stat().st_size, "sha256": digest})
    manifest: Dict[str, Any] = {
        "manifest_version": "tor-lab-2",
        "generated": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "tor_lab_version": tor_lab_version,
        "runner": summary.get("runner", ""),
        "python": sys.version.split()[0],
        "platform": platform.platform(),
        "run_label": summary.get("run_label", run_dir.name),
        "config": config_name,
        "config_fingerprint_sha256": config_fingerprint,
        "seed": int(seed),
        "duration_s": summary.get("duration_s"),
        "all_ok": summary.get("all_ok"),
        "interrupted": bool(summary.get("interrupted", False)),
        "counts": summary.get("counts", {}),
        "n_files": len(files),
        "files": files,
    }
    if extra:
        manifest.update(extra)
    return manifest


def write_manifest(run_dir: Path, manifest: Dict[str, Any]) -> Path:
    """Write ``manifest.json`` into the run folder and return its path.

    ~RU~
    Записать ``manifest.json`` в папку прогона и вернуть её путь.
    """
    path = Path(run_dir) / "manifest.json"
    path.write_text(json.dumps(manifest, indent=1, ensure_ascii=False),
                    encoding="utf-8")
    return path


def write_sha256_sums(run_dir: Path) -> Path:
    """coreutils-style checksum file for the whole results folder.

    ~RU~
    Файл контрольных сумм в стиле coreutils для всей папки результатов.
    """
    run_dir = Path(run_dir)
    lines: List[str] = []
    for f in sorted(run_dir.rglob("*")):
        if not f.is_file() or f.name == "SHA256SUMS.txt":
            continue
        rel = f.relative_to(run_dir).as_posix()
        try:
            digest = sha256_file(f)
        except OSError:
            continue
        lines.append(f"{digest}  {rel}")
    out = run_dir / "SHA256SUMS.txt"
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return out


def verify_sha256_sums(run_dir: Path) -> Dict[str, Any]:
    """Re-check every line of SHA256SUMS.txt (used by tests and --verify).

    Returns ``{'ok', 'bad', 'missing', 'present'}`` counts.

    ~RU~
    Перепроверить каждую строку SHA256SUMS.txt (используется тестами и
    --verify). Возвращает счётчики ``{'ok', 'bad', 'missing', 'present'}``.
    """
    sums = Path(run_dir) / "SHA256SUMS.txt"
    ok, bad, missing = 0, 0, 0
    if not sums.is_file():
        return {"ok": ok, "bad": bad, "missing": missing, "present": False}
    for line in sums.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        digest, _, rel = line.partition("  ")
        f = Path(run_dir) / rel.strip()
        if not f.is_file():
            missing += 1
            continue
        if sha256_file(f) == digest.strip():
            ok += 1
        else:
            bad += 1
    return {"ok": ok, "bad": bad, "missing": missing, "present": True}
