#!/usr/bin/env python3
"""split_volumes.py: pack a trained model back into GitHub-safe volumes.

    python train_kit/split_volumes.py --model train_kit/work/run1/final \
        --out train_kit/work/release

Writes release/Model/model.volNNN (<= 95 MB each), release/Model/SHA256SUMS.txt
and manifest.json, plus release/JSON/aux.* (config, tokenizer, ...), mirroring
the repository layout. Copy both folders over the repo ones to publish the new
model. prepare_model.py --no-verify rebuilds it (the sha256 is in manifest.json).
"""
from __future__ import annotations

import argparse
import shutil
import time
from pathlib import Path

from kit_common import WORK_DIR, sha256_of, write_json

SMALL = ["config.json", "generation_config.json", "tokenizer.json",
         "tokenizer_config.json", "merge_provenance.json", "expansion.json",
         "training_info.json"]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--model", type=Path, required=True)
    ap.add_argument("--out", type=Path, default=WORK_DIR / "release")
    ap.add_argument("--vol-mb", type=int, default=95)
    args = ap.parse_args()

    shards = sorted(args.model.glob("model*.safetensors"))
    if len(shards) != 1:
        raise SystemExit(f"expected one model.safetensors in {args.model}, got {shards}; "
                         "save with save_pretrained(max_shard_size='10GB')")
    big = shards[0]
    vol_dir = args.out / "Model"
    json_dir = args.out / "JSON"
    vol_dir.mkdir(parents=True, exist_ok=True)
    json_dir.mkdir(parents=True, exist_ok=True)

    vol_bytes = args.vol_mb * 1024 * 1024
    sums = []
    with open(big, "rb") as f:
        i = 0
        while chunk := f.read(vol_bytes):
            name = f"model.vol{i:03d}"
            (vol_dir / name).write_bytes(chunk)
            sums.append(f"{sha256_of(vol_dir / name)}  {name}  {len(chunk)}")
            i += 1
    (vol_dir / "SHA256SUMS.txt").write_text("\n".join(sums) + "\n", encoding="utf-8")

    for name in SMALL:
        if (args.model / name).exists():
            shutil.copyfile(args.model / name, json_dir / f"aux.{name}")
    if (args.model / "chat_template.jinja").exists():
        (json_dir / "jsonl").mkdir(exist_ok=True)
        shutil.copyfile(args.model / "chat_template.jinja",
                        json_dir / "jsonl" / "aux.chat_template.jinja")

    write_json(vol_dir / "manifest.json", {
        "pattern": "model.volNNN byte slices, concatenated in order",
        "n_volumes": i,
        "source": str(args.model),
        "source_sha256": sha256_of(big),
        "source_bytes": big.stat().st_size,
        "vol_mb": args.vol_mb,
        "built_at": time.strftime("%Y-%m-%dT%H:%M:%S"),
    })
    print(f"[split] {i} volumes -> {vol_dir}; aux files -> {json_dir}")


if __name__ == "__main__":
    main()
