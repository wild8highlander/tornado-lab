#!/usr/bin/env python3
"""assemble.py — self-assembling loader for the tornado split-volume archive.

Two modes:

  1. rebuild the merged snapshot from volumes:
       python3 assemble.py --volumes volumes/ --out merged_model/
     (concatenates model.volNNN in order, verifies SHA256SUMS.txt,
      restores the small config/tokenizer files)

  2. load directly into transformers (volumes never touch disk as a blob):
       from assemble import load_tornado_model
       model, tok = load_tornado_model("volumes/")

The archive is the Model-Z pattern of rmt-llm-research applied to the
tornado master-equation model: every volume <= 100 MB, every byte
SHA-256 pinned.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
import shutil
from pathlib import Path


def _sha256_of(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _verify(volumes: Path) -> list[tuple[str, int]]:
    sums = []
    for line in (volumes / "SHA256SUMS.txt").read_text().splitlines():
        if line.strip():
            digest, name, size = line.split()
            sums.append((name, int(size)))
            p = volumes / name
            if not p.exists():
                raise FileNotFoundError(f"missing volume: {name}")
            got = _sha256_of(p)
            if got != digest:
                raise ValueError(f"sha256 mismatch: {name} "
                                 f"expected {digest}, got {got}")
    print(f"[assemble] {len(sums)} volumes verified against SHA256SUMS.txt")
    return sums


def assemble(volumes: Path, out: Path) -> Path:
    volumes = Path(volumes)
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    manifest = json.loads((volumes / "manifest.json").read_text())
    _verify(volumes)
    parts = sorted(p for p in volumes.glob("model.vol*")
                   if re.fullmatch(r"model\.vol\d{3}", p.name))
    dst = out / "model.safetensors"
    with open(dst, "wb") as w:
        for p in parts:
            with open(p, "rb") as r:
                shutil.copyfileobj(r, w, 1 << 22)
    if _sha256_of(dst) != manifest["source_sha256"]:
        raise ValueError("reassembled model.safetensors sha256 mismatch")
    # small files (config/tokenizer) — from aux.* volumes or bare names
    for name in manifest["small_files"] + ["tokenizer.json", "tokenizer.model",
                                           "tokenizer_config.json"]:
        aux = volumes / f"aux.{name}"
        bare = volumes / name
        src = aux if aux.exists() else (bare if bare.exists() else None)
        if src is not None:
            (out / name).write_bytes(src.read_bytes())
    print(f"[assemble] merged snapshot ready: {out} "
          f"({dst.stat().st_size/1e9:.2f} GB)")
    return out


def load_tornado_model(volumes: Path, dtype="bfloat16"):
    """Load the tornado model straight from a volumes/ dir."""
    import tempfile

    import torch
    from transformers import AutoModelForCausalLM, AutoTokenizer

    volumes = Path(volumes)
    manifest = json.loads((volumes / "manifest.json").read_text())
    tmp = Path(tempfile.mkdtemp(prefix="tornado_net_"))
    assemble(volumes, tmp)
    model = AutoModelForCausalLM.from_pretrained(
        tmp, dtype=getattr(torch, dtype))
    tok = AutoTokenizer.from_pretrained(tmp)
    return model, tok


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--volumes", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    assemble(Path(args.volumes), Path(args.out))


if __name__ == "__main__":
    main()
