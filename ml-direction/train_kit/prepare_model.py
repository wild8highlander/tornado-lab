#!/usr/bin/env python3
"""prepare_model.py: rebuild a loadable Hugging Face model dir from the repo.

    python train_kit/prepare_model.py --out train_kit/work/merged

Concatenates ../Model/model.volNNN in order, checks the pinned SHA-256 of
the merged weights (base + A1 + A2), and restores config, generation
config, tokenizer and chat template from ../JSON.
"""
from __future__ import annotations

import argparse
import re
import shutil
from pathlib import Path

from kit_common import (JSON_DIR, JSONL_DIR, MERGED_SHA256, VOLUMES_DIR,
                        WORK_DIR, read_json, sha256_of, write_json)

AUX_FILES = {
    "aux.config.json": "config.json",
    "aux.generation_config.json": "generation_config.json",
    "aux.tokenizer.json": "tokenizer.json",
    "aux.tokenizer_config.json": "tokenizer_config.json",
    "aux.merge_provenance.json": "merge_provenance.json",
    "aux.expansion.json": "expansion.json",
    "aux.training_info.json": "training_info.json",
}


def prepare(volumes: Path, out: Path, verify: bool = True) -> Path:
    out.mkdir(parents=True, exist_ok=True)
    parts = sorted(p for p in volumes.iterdir()
                   if re.fullmatch(r"model\.vol\d{3}", p.name))
    if not parts:
        raise FileNotFoundError(f"no model.volNNN files in {volumes}")
    dst = out / "model.safetensors"
    with open(dst, "wb") as w:
        for p in parts:
            with open(p, "rb") as r:
                shutil.copyfileobj(r, w, 1 << 22)
    print(f"[prepare] {len(parts)} volumes -> {dst} "
          f"({dst.stat().st_size / 1e9:.2f} GB)")

    if verify:
        got = sha256_of(dst)
        if got != MERGED_SHA256:
            raise ValueError(f"merged weights sha256 mismatch: {got}")
        print("[prepare] sha256 OK (base + A1 + A2, as shipped)")

    for src_name, dst_name in AUX_FILES.items():
        src = JSON_DIR / src_name
        if src.exists():
            shutil.copyfile(src, out / dst_name)
    template = JSONL_DIR / "aux.chat_template.jinja"
    if template.exists():
        shutil.copyfile(template, out / "chat_template.jinja")

    prov = read_json(out / "merge_provenance.json") if (out / "merge_provenance.json").exists() else {}
    prov["lora_state"] = "A1 and A2 are already merged into these weights"
    write_json(out / "merge_provenance.json", prov)
    print(f"[prepare] model dir ready: {out}")
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--volumes", type=Path, default=VOLUMES_DIR)
    ap.add_argument("--out", type=Path, default=WORK_DIR / "merged")
    ap.add_argument("--no-verify", action="store_true",
                    help="skip the sha256 check (use for your own re-split models)")
    args = ap.parse_args()
    prepare(args.volumes, args.out, verify=not args.no_verify)


if __name__ == "__main__":
    main()
